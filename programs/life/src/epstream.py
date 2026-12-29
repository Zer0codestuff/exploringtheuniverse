"""Search 3: narrow lines in single visits, bulk epoch RVS spectra of the golden sample (stars to about G 16).
Usage: epstream.py <worker> <nworkers> [dev]. Resumable per file (epout/star/<file>.parquet). Frame of the Sun.

For each star: weighted clipped mean of all visits = template; residual of each visit, minus a running mean over 41 bins; matched filter
(1, 3, 8 bins) in units of max(1, robust scatter). A peak: S3 >= 6, or S3 >= 5 with a second visit of the same star with S3 >= 5 within 1 bin.
Also per star the constant line statistic (sum over visits of the local-continuum matched filter) is NOT done here (see stream.py)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import safe
import os, sys, io, time, threading, queue, ctypes
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from numba import njit
import rvsio as R, linefind as L
O = R.D + "epout/"; NB = R.NB; KI = np.array([0, 1, 3]); KM, KH = L.KM[KI], L.KH[KI]
KW = np.array([(L.K[i] ** 2).sum() for i in KI])

@njit(cache=True, fastmath=False)
def star(f, e, KM, KH, KW, out, mx, c0, base, srow, meanS, mpad=41):
    """Peaks (row, bin, S1, S3, S8, residual, template, sign) of the visits of one star. Returns new count."""
    nv, nb = f.shape; P = KH.max(); c = c0; r = np.empty((nv, nb), np.float32); w = np.empty((nv, nb), np.float32)
    m = np.zeros(nb); sw = np.zeros(nb)
    for v in range(nv):
        for j in range(nb):
            g = np.isfinite(f[v, j]) and np.isfinite(e[v, j]) and e[v, j] > 0
            w[v, j] = 1 / (e[v, j] * e[v, j]) if g else 0.0
    for it in range(3):
        a = np.zeros(nb); b = np.zeros(nb)
        for v in range(nv):
            for j in range(nb):
                if w[v, j] > 0:
                    x = f[v, j]
                    if it > 0:
                        s = 1 / np.sqrt(w[v, j]); lim = 4 * s if it == 2 else 6 * s
                        d = x - m[j]
                        if d > lim: x = m[j] + lim * 0.25
                        elif d < -lim: x = m[j] - lim * 0.25
                    a[j] += w[v, j] * x; b[j] += w[v, j]
        for j in range(nb):
            m[j] = a[j] / b[j] if b[j] > 0 else 0.0; sw[j] = b[j]
    h = mpad // 2; Sall = np.zeros((3, nv, nb), np.float32); buf = np.empty(nb, np.float32); rw = np.zeros(nb + 2 * P, np.float32); ww = np.zeros(nb + 2 * P, np.float32); gg = np.zeros(nb + 2 * P, np.float32)
    cs = np.zeros(nb + 1); cn = np.zeros(nb + 1); q = np.empty(nb, np.float32)
    for v in range(nv):
        for j in range(nb):
            r[v, j] = f[v, j] - m[j] if w[v, j] > 0 else 0.0
        for j in range(nb):
            if w[v, j] > 0:
                s = 1 / np.sqrt(w[v, j]); x = r[v, j]; x = min(max(x, -4 * s), 4 * s); cs[j + 1] = cs[j] + x; cn[j + 1] = cn[j] + 1
            else:
                cs[j + 1] = cs[j]; cn[j + 1] = cn[j]
        for j in range(nb):
            lo = max(0, j - h); hi = min(nb, j + h + 1); n = cn[hi] - cn[lo]
            q[j] = (cs[hi] - cs[lo]) / n if n > 0 else 0.0
        for j in range(nb):
            if w[v, j] > 0: r[v, j] -= q[j]
            rw[P + j] = r[v, j] * w[v, j]; ww[P + j] = w[v, j]; gg[P + j] = 1.0 if w[v, j] > 0 else 0.0
        for k in range(3):
            num = np.zeros(nb, np.float32); den = np.zeros(nb, np.float32); fr = np.zeros(nb, np.float32)
            for t in range(-KH[k], KH[k] + 1):
                a1 = KM[k, t + KH[k]]; L._acc(num, a1, rw[P + t:P + t + nb]); L._acc(den, np.float32(a1 * a1), ww[P + t:P + t + nb]); L._acc(fr, np.float32(a1 * a1), gg[P + t:P + t + nb])
            for j in range(nb):
                Sall[k, v, j] = num[j] / np.sqrt(den[j]) if fr[j] > 0.8 * KW[k] else 0.0
                buf[j] = abs(Sall[k, v, j])
            md = 1.4826 * np.median(buf[::2])
            if md > 1:
                for j in range(nb): Sall[k, v, j] /= md
        meanS[srow + v] = md
    cntp = np.zeros(nb, np.int32); cntm = np.zeros(nb, np.int32)                # visits with a local extremum above 5
    pk = np.zeros((nv, nb), np.int8)
    for v in range(nv):
        for j in range(1, nb - 1):
            s = Sall[1, v, j]; a1 = abs(s)
            if a1 >= 5 and a1 >= abs(Sall[1, v, j - 1]) and a1 > abs(Sall[1, v, j + 1]):
                if s > 0: pk[v, j] = 1; cntp[j] += 1
                else: pk[v, j] = -1; cntm[j] += 1
    for v in range(nv):
        for j in range(1, nb - 1):
            if pk[v, j] == 0: continue
            cn1 = cntp if pk[v, j] > 0 else cntm
            rep = cn1[j - 1] + cn1[j] + cn1[j + 1]
            if (abs(Sall[1, v, j]) >= 6 or rep >= 2) and c < mx:
                out[c, 0] = base + v; out[c, 1] = j; out[c, 2] = Sall[0, v, j]; out[c, 3] = Sall[1, v, j]; out[c, 4] = Sall[2, v, j]; out[c, 5] = r[v, j]; out[c, 6] = m[j]; out[c, 7] = rep; c += 1
    return c

def dense(col):
    c = col.combine_chunks(); off = c.offsets.to_numpy(); a = c.flatten().to_numpy(zero_copy_only=False).astype(np.float32, copy=False)
    if len(a) == len(c) * NB: return a.reshape(len(c), NB)
    o = np.full((len(c), NB), np.nan, np.float32); n = np.diff(off)
    for i in np.nonzero(n == NB)[0]: o[i] = a[off[i] - off[0]:off[i] - off[0] + NB]
    return o

def process(buf):
    p = pq.ParquetFile(io.BytesIO(buf)); carry = None; pks, stars = [], []
    ng = p.metadata.num_row_groups
    for g in range(ng):
        T = p.read_row_group(g, columns=["source_id", "transit_id", "flux", "flux_error", "obs_time_rv", "combined_ccds", "deblended_ccds", "is_contaminated"])
        f, e = dense(T["flux"]), dense(T["flux_error"]); M = T.drop(["flux", "flux_error"]).to_pandas(); del T
        if carry is not None:
            f = np.concatenate([carry[0], f]); e = np.concatenate([carry[1], e]); M = pd.concat([carry[2], M], ignore_index=True)
        sid = M.source_id.values; cut = np.r_[0, np.nonzero(np.diff(sid))[0] + 1, len(sid)]
        last = len(cut) - 1
        if g < ng - 1:
            last -= 1; carry = (f[cut[last]:].copy(), e[cut[last]:].copy(), M.iloc[cut[last]:].reset_index(drop=True))
        out = np.zeros((200000, 8), np.float64); md = np.zeros(len(sid), np.float32); c = 0; ok = (M.combined_ccds.values >= 1)
        for i in range(last):
            a, b = cut[i], cut[i + 1]
            if b - a < 4: continue
            c0 = c; c = star(f[a:b], e[a:b], KM, KH, KW, out, len(out), c, a, a, md)
            stars.append((sid[a], b - a, c - c0, np.nanmedian(md[a:b])))
        o = out[:c]; i = o[:, 0].astype(int)
        d = pd.DataFrame(dict(source_id=sid[i], transit_id=M.transit_id.values[i], t=pd.to_numeric(M.obs_time_rv).values[i].astype(np.float32), nc=M.combined_ccds.values[i].astype(np.int8), ndb=M.deblended_ccds.values[i].astype(np.int8),
            cont=M.is_contaminated.values[i].astype(bool), bin=o[:, 1].astype(np.int16), S1=o[:, 2].astype(np.float32), S3=o[:, 3].astype(np.float32), S8=o[:, 4].astype(np.float32), r=o[:, 5].astype(np.float32), m=o[:, 6].astype(np.float32), rep=o[:, 7].astype(np.int16)))
        d["e"] = e[i, d.bin.values] if len(d) else np.float32(0)
        pks.append(d)
    return pd.concat(pks, ignore_index=True), pd.DataFrame(stars, columns=["source_id", "nv", "npk", "mad"])

def main():
    k, nw = int(sys.argv[1]), int(sys.argv[2]); os.makedirs(O + "star", exist_ok=True); os.makedirs(O + "peak", exist_ok=True)
    fl = pd.read_parquet(R.D + "files_gsrvs.parquet").sort_values("key").reset_index(drop=True); fl["b"] = fl.key.str.split("/").str[-1].str[:-8].str.replace("RvsEpochSpectrumGoldenSample_", "")
    fl["dev"] = np.arange(len(fl)) % 200 == 77
    if len(sys.argv) > 3: fl = fl[fl.dev]
    fl = fl.sample(frac=1, random_state=3).reset_index(drop=True); fl = fl[fl.index % nw == k]
    todo = [x for x in fl.itertuples() if not os.path.exists(f"{O}star/{x.b}.parquet")]; print(len(fl), "files,", len(todo), "to do", flush=True)
    qu = queue.Queue(1); gate = threading.Semaphore(1)
    def loader():
        for x in todo:
            gate.acquire()
            try: qu.put((x, R.get(x.key, x.size)))
            except Exception as ex: print("LOAD FAIL", x.b, repr(ex)[:200], flush=True); gate.release()
        qu.put(None)
    threading.Thread(target=loader, daemon=True).start(); t0 = time.time(); nd = 0; tc = 0
    while True:
        it = qu.get()
        if it is None: break
        x, buf = it; it = None; gate.release(); t1 = time.time(); d, s = process(buf); buf = None; tc += time.time() - t1
        safe.parquet(d, f"{O}peak/{x.b}.parquet"); safe.parquet(s, f"{O}star/{x.b}.parquet"); nd += 1
        pa.default_memory_pool().release_unused(); ctypes.CDLL("libc.so.6").malloc_trim(0)
        if nd % 10 == 0 or nd < 3: print(f"{time.strftime('%H:%M')} {nd}/{len(todo)} {(time.time()-t0)/nd:.1f}s/file cpu {tc/nd:.1f}", flush=True)
    print("DONE", flush=True)
if __name__ == "__main__":
    main()
