"""Resumable stream over all RvsMeanSpectrum files. Usage: stream.py <worker> <nworkers> [dev]
Per file: out/star/*.parquet (compact numbers per star), out/peak/*.parquet (all |S| >= 4.5), out/spec/*.npz (full spectra of |S| >= 6 or
high chi square, and a random 1 in 2000 sample). Residual stacks are accumulated in memory and written with the list of files they hold."""
import os, sys, time, threading, queue
import numpy as np, pandas as pd, pyarrow as pa, ctypes
from numba import njit
import rvsio as R, linefind as L
sys.path.insert(0, R.ROOT + "/programs/allsky")
import remote as RR
O = R.D + "out/"; THR, THRSPEC, CHISPEC = 4.5, 6.0, 1.6
TB = np.array([3500, 4000, 4500, 5000, 5500, 6000, 7000, 9000, 15000]); SB = np.array([1, 3, 10, 30])
NT, NS = len(TB) + 1, len(SB) + 1
NBX = R.NB

def region_rv(reg, FR):
    r = FR[FR.reg == reg]; out = []
    for x in r.itertuples():
        f, p = RR.footer(RR.CDN + x.key, x.size); md = p.metadata
        cols = ["source_id", "radial_velocity_single", "radial_velocity_single_is_valid", "external_apparent_grvs", "rv_template_teff",
                "rv_template_logg", "fraction_emission_lines"]
        for g in range(md.num_row_groups):
            for a, b in RR.spans(md, cols, [g]):
                f.add(a, RR.rng(RR.CDN + x.key, a, b))
            out.append(p.read_row_group(g, columns=cols).to_pandas()); f.seg = f.seg[:1]
    return pd.concat(out).drop_duplicates("source_id").set_index("source_id")

@njit(cache=True)
def add(r, w, ok, S3, rv, good, cls, cell, A, B, CID):
    """Weighted residual sums. A[class, frame(star, Sun), (sum w r, sum w, sum of 5 sigma emission, absorption counts), bin];
    B[cell, valid velocity, (sum w r, sum w), bin] in the frame of the Sun."""
    ns, nb = r.shape
    for i in range(ns):
        c = cls[i]
        if c < 0:
            continue
        z = rv[i] / 299792.458
        for j in range(nb):
            if not ok[i, j]:
                continue
            v = 1.0 / (1.0 / w[i, j] + 2.5e-5); x = r[i, j]
            if x * x * w[i, j] > 25:
                x = 0.0; v = 0.0
            q = int(np.rint(((846.0 + 0.025 * j) * (1 + z) - 846.0) / 0.025))
            inb = 0 <= q < nb
            if good[i]:
                A[c, 0, 0, j] += v * x; A[c, 0, 1, j] += v
                if S3[i, j] > 5: A[c, 0, 2, j] += 1
                if S3[i, j] < -5: A[c, 0, 3, j] += 1
            if inb:
                g = 0 if good[i] else 1
                A[c, 1, 0, q] += v * x; A[c, 1, 1, q] += v
                if S3[i, j] > 5: A[c, 1, 2, q] += 1
                if S3[i, j] < -5: A[c, 1, 3, q] += 1
                B[cell[i], g, 0, q] += v * x; B[cell[i], g, 1, q] += v

def main():
    k, nw = int(sys.argv[1]), int(sys.argv[2]); dev = len(sys.argv) > 3
    for d in ("star", "peak", "spec", "stack"): os.makedirs(O + d, exist_ok=True)
    fl = R.files(); fl["reg"] = fl.key.str.extract(r"region=([^/]+)")[0]; fl["b"] = fl.key.str.split("/").str[-1].str[:-8].str.replace("RvsMeanSpectrum_", "")
    FR = pd.read_parquet(R.D + "files_AllSourceRvs.parquet"); FR["reg"] = FR.key.str.extract(r"region=([^/]+)")[0]
    if dev:
        fl = fl[[os.path.exists(R.D + "raw/" + os.path.basename(x)) for x in fl.key]]
    regs = np.array(sorted(fl.reg.unique())); np.random.default_rng(1).shuffle(regs); order = {r: i for i, r in enumerate(regs)}
    fl["o"] = fl.reg.map(order); fl = fl[fl.o % nw == k].sort_values(["o", "b"])
    inst = set()
    for a in os.listdir(O + "stack"):
        if a.endswith(".npz") and ".tmp" not in a: inst |= set(np.load(O + "stack/" + a)["files"].tolist())
    todo = [x for x in fl.itertuples() if x.b not in inst or not os.path.exists(f"{O}star/{x.b}.parquet")]     # redo files lost before a stack was written
    print(len(fl), "files,", len(todo), "to do", flush=True)
    Q = L.basis(40); A = np.zeros((NT * 2 * NS, 2, 4, NBX)); B = {}; names = []
    qu = queue.Queue(1); gate = threading.Semaphore(1)                       # at most one file waiting besides the one in work
    def loader():
        reg, t = None, None
        for x in todo:
            gate.acquire()
            try:
                if x.reg != reg: t = region_rv(x.reg, FR); reg = x.reg
                qu.put((x, R.get(x.key, x.size), t))
            except Exception as ex:
                print("LOAD FAIL", x.b, repr(ex)[:200], flush=True); gate.release()
        qu.put(None)
    threading.Thread(target=loader, daemon=True).start()
    def flush():
        nonlocal A, B, names
        if names:
            ids = np.array(sorted(B)); np.savez_compressed(f"{O}stack/{k}_{int(time.time())}.tmp.npz", A=A, cell=ids, B=np.stack([B[i] for i in ids]).astype(np.float32), files=np.array(names))
            t = [f for f in os.listdir(O + "stack") if f.startswith(f"{k}_") and f.endswith(".tmp.npz")]
            for f in t: os.rename(O + "stack/" + f, O + "stack/" + f.replace(".tmp", ""))
        A = np.zeros_like(A); B = {}; names = []
    t0 = time.time(); nd = 0
    while True:
        it = qu.get()
        if it is None: break
        x, buf, T = it; it = None; gate.release(); stars, pks, specs = [], [], []
        for m, f, e, n in R.groups(buf):
            r, w, ok, mod, c, sn, err = L.residual(f, e, n, m.combined_ccds.values, Q); S, mad = L.stat(r, w)
            chi, pk = L.summary(r, w, ok, S, Q.shape[1])
            t = T.reindex(m.source_id.values); rv = t.radial_velocity_single.fillna(0).values.astype(np.float64)
            rv = np.where(m.combination_method.values == 0, 0, rv); te = t.rv_template_teff.values; lg = t.rv_template_logg.values
            good = (~m.invalid_radial_velocity.values.astype(bool)) & np.isfinite(t.radial_velocity_single.values)
            cls = np.where(np.isfinite(te) & (sn > 0), (np.searchsorted(TB, np.nan_to_num(te), "right") * 2 + (np.nan_to_num(lg, nan=5) < 3.5)) * NS + np.searchsorted(SB, sn), -1)
            cls = np.where((chi > 3) | m.is_contaminated.values, -1, cls).astype(np.int64)
            hp = (m.source_id.values >> (35 + 2 * 8)).astype(np.int64); uh, inv = np.unique(hp, return_inverse=True)   # level 4 cells
            b = np.zeros((len(uh), 2, 2, NBX)); add(r, w, ok, S[1], rv, good, cls, inv.astype(np.int64), A, b, uh)
            for q, h in enumerate(uh): B[int(h)] = B.get(int(h), 0) + b[q]
            flag = (m.is_contaminated.values * 1 + m.has_spikes.values * 2 + m.invalid_radial_velocity.values * 4 + (m.normalisation_method.values == 4) * 8 + m.combination_method.values * 16).astype(np.uint8)
            s = pd.DataFrame(dict(source_id=m.source_id.values, nccd=m.combined_ccds.values.astype(np.int16), ntr=m.combined_transits.values.astype(np.int16), flag=flag,
                sn=sn.astype(np.float16), err=err.astype(np.float16), chi=np.minimum(chi, 6e4).astype(np.float16), grvs=t.external_apparent_grvs.values.astype(np.float16),
                teff=np.nan_to_num(te).astype(np.uint16), logg=(np.nan_to_num(lg) * 10).astype(np.int8), pS=pk[:, 0].astype(np.float16), pb=pk[:, 1].astype(np.int16), pw=pk[:, 2].astype(np.int8),
                dS=pk[:, 3].astype(np.float16), db=pk[:, 4].astype(np.int16), dw=pk[:, 5].astype(np.int8)))
            hi = sn > 10; co = np.full((len(s), 52), np.nan, np.float16); co[hi] = c[hi]
            for q in range(52): s[f"c{q}"] = co[:, q]
            stars.append(s); want = np.zeros(len(s), bool)
            for sg in (1, -1):
                o = L.peaks(S, THR, sg)
                if not len(o): continue
                i, j, q = o.T
                d = pd.DataFrame(dict(source_id=m.source_id.values[i], bin=j.astype(np.int16), wid=q.astype(np.int8), sgn=np.int8(sg), f=f[i, j], r=r[i, j], e=e[i, j], n=n[i, j], nccd=m.combined_ccds.values[i].astype(np.int16),
                    sn=sn[i], chi=chi[i], rv=rv[i].astype(np.float32), grvs=t.external_apparent_grvs.values[i].astype(np.float32), teff=np.nan_to_num(te[i]).astype(np.float32), flag=flag[i], fem=t.fraction_emission_lines.values[i].astype(np.float32)))
                for v in range(5): d[f"S{v}"] = S[v, i, j]
                pks.append(d); want[i[np.abs(S[q, i, j]) >= THRSPEC]] = True
            want |= ((chi > CHISPEC) & (sn > 3))
            smp = (m.source_id.values // 7919) % 2000 == 0
            g = want | smp
            if g.any(): specs.append((m.source_id.values[g], f[g], e[g], n[g], (want * 1 + smp * 2)[g]))
        if specs:
            z = [np.concatenate([a[q] for a in specs]) for q in range(5)]
            np.savez_compressed(f"{O}spec/{x.b}.npz", id=z[0], f=z[1], e=z[2], n=z[3], why=z[4].astype(np.int8))
        buf = None
        if not pks:                                                              # a small file without any peak: empty table with the usual columns
            pks = [pd.read_parquet(next(O + "peak/" + p for p in sorted(os.listdir(O + "peak")) if p.endswith(".parquet"))).iloc[:0]]
        pd.concat(pks).to_parquet(f"{O}peak/{x.b}.parquet", compression="zstd")
        names.append(x.b); nd += 1; pa.default_memory_pool().release_unused(); ctypes.CDLL('libc.so.6').malloc_trim(0)
        pd.concat(stars).to_parquet(f"{O}star/{x.b}.tmp", compression="zstd"); os.rename(f"{O}star/{x.b}.tmp", f"{O}star/{x.b}.parquet")
        if nd % 10 == 0: print(f"{time.strftime('%H:%M')} {nd}/{len(todo)} {(time.time()-t0)/nd:.1f}s/file", flush=True)
        if len(names) >= 15: flush()
    flush(); print("DONE", flush=True)
if __name__ == "__main__":
    main()
