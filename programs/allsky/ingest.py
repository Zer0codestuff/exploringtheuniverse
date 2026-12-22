"""All-sky pass over Golden_sample/EpochAstrometryGoldenSample (G < 16).  Resumable, one output pair per input file.

Reads 11 of 37 columns by range request (no raw file is stored). Scan angle comes from the two parallax factors plus the
Gaia ephemeris, and time from transit_id, which halves the volume. AF CCDs are combined robustly into one normal point per transit.

data/allsky/tr/<name>.parquet   one row per kept transit, grouped by source in the order of the source table
   t  int32  barycentric seconds from J2017.5 TCB        th uint32 scan angle [2 pi / 2^22 rad]
   w  int32  along-scan position [micro-arcsec]          s  uint8  formal error of the mean: 1e-3*exp(k/25) mas
   x  uint8  within-transit reduced chi2: 0.01*exp(k/25) q  uint8  bits 0-3 CCDs kept, 4 FoV 2, 5 multipeak, 6 blended, 7 CCDs clipped
data/allsky/src/<name>.parquet  source_id, n (kept rows), ntot, ra0, dec0, g, nueff, exn
Usage: ingest.py nproc [maxfiles]
"""
import os, sys, time, signal, traceback, concurrent.futures as cf, multiprocessing as mp
import numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq, healpy as hp
from numba import njit
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import remote, ephem
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); OUT = ROOT + "/data/allsky"
C = ["source_id", "transit_id", "ra0", "dec0", "parallax_factor_al", "parallax_factor_ac", "centroid_pos_al", "centroid_pos_error_al",
     "ccd_proc_flags", "transit_proc_flags", "multipeak", "blended", "g_mag", "nu_eff_used_in_astrometry", "agis_source_excess_noise"]

@njit(cache=True, nogil=True)
def binit(o, w, e, fl, of):
    n = len(o) - 1; W = np.full(n, np.nan); S = np.zeros(n); X = np.zeros(n); K = np.zeros(n, np.uint8); CL = np.zeros(n, np.uint8)
    a = np.empty(16); b = np.empty(16)
    for i in range(n):
        m = 0
        for j in range(1, min(o[i + 1] - o[i], 10)):
            v = w[o[i] + j]; s = e[o[i] + j]; f = fl[of[i] + j] if of[i] + j < of[i + 1] else 0
            if not (np.isfinite(v) and np.isfinite(s) and s > 0) or abs(v) > 1e5: continue
            if f & 1056 or not ((f & 15) == 0 or (f & 15) == 4 or (f & 15) == 9): continue
            a[m] = v; b[m] = s; m += 1
        if m < 3: continue
        med = np.median(a[:m]); mad = 1.4826 * np.median(np.abs(a[:m] - med)) + 1e-9
        P = 0.; Q = 0.; R = 0.; k = 0
        for j in range(m):
            if abs(a[j] - med) < 4 * max(mad, b[j]):
                p = 1 / b[j] ** 2; P += p; Q += p * (a[j] - med); R += p * (a[j] - med) ** 2; k += 1
        if k < 3: continue
        W[i] = med + Q / P; S[i] = 1 / np.sqrt(P); X[i] = (R - Q * Q / P) / (k - 1); K[i] = k; CL[i] = m > k
    return W, S, X, K, CL

def process(T):
    g = lambda c: T[c].combine_chunks(); f = lambda c: g(c).to_numpy(zero_copy_only=False).astype(float)
    sid = g("source_id").to_numpy(); tid = g("transit_id").to_numpy(); ra, de = f("ra0"), f("dec0")
    w, e, fl = g("centroid_pos_al"), g("centroid_pos_error_al"), g("ccd_proc_flags")
    v = lambda a, t: a.values.to_numpy(zero_copy_only=False).astype(t)
    assert (np.diff(w.offsets.to_numpy()) == np.diff(e.offsets.to_numpy())).all()
    W, S, X, K, CL = binit(w.offsets.to_numpy(), v(w, float), v(e, float), v(fl, np.int64), fl.offsets.to_numpy())
    t = ephem.tcb(tid); e_, n_, r_ = ephem.triad(ra, de); P = ephem.pos(t)
    pE, pN = -(P * e_).sum(1), -(P * n_).sum(1); fa, fc = f("parallax_factor_al"), f("parallax_factor_ac")
    th = np.mod(np.arctan2(pE, pN) + np.arctan2(fc, fa), 2 * np.pi)
    tb = t + (P * r_).sum(1) * 499.004784 - ephem.TREF
    ok = np.isfinite(W) & np.isfinite(th) & (((g("transit_proc_flags").to_numpy(zero_copy_only=False).astype(np.int64) >> 15) & 1) == 0)
    mpk = g("multipeak").to_numpy(zero_copy_only=False).astype(bool); bl = g("blended").to_numpy(zero_copy_only=False).astype(bool)
    b = np.r_[0, np.where(np.diff(sid))[0] + 1]; n = np.add.reduceat(ok.astype(np.int32), b); ntot = np.diff(np.r_[b, len(sid)])
    q = K | (((tid >> 15) & 3) == np.uint8(1)).astype(np.uint8) << 4 | mpk.astype(np.uint8) << 5 | bl.astype(np.uint8) << 6 | CL << 7
    lg = lambda x, z: np.clip(np.round(25 * np.log(np.maximum(x, 1e-9) / z)), 0, 255).astype(np.uint8)
    tr = pa.table(dict(t=np.round(tb[ok]).astype(np.int32), th=(np.round(th[ok] / (2 * np.pi) * 2 ** 22).astype(np.uint32) & (2 ** 22 - 1)),
                       w=np.round(W[ok] * 1e3).astype(np.int32), s=lg(S[ok], 1e-3), x=lg(X[ok], 1e-2), q=q[ok].astype(np.uint8)))
    src = pa.table(dict(source_id=sid[b], n=n, ntot=ntot.astype(np.int32), ra0=ra[b], dec0=de[b], g=f("g_mag")[b].astype(np.float32),
                        nueff=f("nu_eff_used_in_astrometry")[b].astype(np.float32), exn=f("agis_source_excess_noise")[b].astype(np.float32)))
    return tr, src

def one(a):
    key, size = a; name = os.path.basename(key)[len("EpochAstrometryGoldenSample_"):-8]; t0 = time.time()
    try:
        u = remote.CDN + key; f, p = remote.footer(u, size, 1 << 16); sp = remote.spans(p.metadata, C, range(p.metadata.num_row_groups), 1 << 17)
        with cf.ThreadPoolExecutor(int(os.environ.get("CONN", 1))) as ex:
            for z in ex.map(lambda x: (x[0], remote.rng(u, *x)), sp): f.add(*z)
        t1 = time.time(); mb = sum(b - a for a, b in sp) / 1e6
        tr, src = process(pq.ParquetFile(f).read(columns=C, use_threads=False))
        o = f"{OUT}/tr/{name}.parquet"
        pq.write_table(tr, o + ".tmp", compression="zstd", use_dictionary=["q", "s", "x"],
                       column_encoding=dict(t="BYTE_STREAM_SPLIT", th="BYTE_STREAM_SPLIT", w="BYTE_STREAM_SPLIT"))
        pq.write_table(src, f"{OUT}/src/{name}.parquet", compression="zstd"); os.replace(o + ".tmp", o)
        return name, len(src), len(tr), mb, os.path.getsize(o) / 1e6, t1 - t0, time.time() - t1, ""
    except Exception:
        return name, 0, 0, 0, 0, time.time() - t0, 0, traceback.format_exc()[-400:]

def batch(L):
    with cf.ThreadPoolExecutor(int(os.environ.get("THR", 2))) as ex: return list(ex.map(one, L))

def absb(key):
    r = key.split("region=")[1].split("/")[0]; L = len(r) - 1; px = int(r[0], 16) * 4 ** L + (int(r[1:], 4) if L else 0)
    lo, la = hp.pix2ang(2 ** L, px, nest=True, lonlat=True)
    return abs(np.degrees(np.arcsin(np.sin(np.radians(la)) * np.sin(np.radians(27.12825)) + np.cos(np.radians(la)) * np.cos(np.radians(27.12825)) * np.cos(np.radians(lo - 192.85948)))))

if __name__ == "__main__":
    os.makedirs(OUT + "/tr", exist_ok=True); os.makedirs(OUT + "/src", exist_ok=True)
    d = pd.read_parquet(OUT + "/files_astro.parquet"); d = d[d.key.str.endswith(".parquet")]
    done = {x[:-8] for x in os.listdir(OUT + "/tr") if x.endswith(".parquet")}
    d["b"] = d.key.map(absb); d = d[~d.key.map(lambda k: os.path.basename(k)[len("EpochAstrometryGoldenSample_"):-8] in done)].sort_values("b", kind="stable")
    if len(sys.argv) > 2: d = d.head(int(sys.argv[2]))
    print(time.strftime("%F %T"), "todo", len(d), flush=True); t0 = time.time(); MB = N = S = B = 0
    log = open(OUT + "/ingest.log", "a", buffering=1)
    with mp.get_context("spawn").Pool(int(sys.argv[1]), maxtasksperchild=40) as pool:
        L = list(zip(d.key, d["size"])); open(OUT + "/ingest.lock", "w").close()
        for i, r in enumerate(x for B8 in pool.imap_unordered(batch, [L[j:j + 8] for j in range(0, len(L), 8)]) for x in B8):
            MB += r[3]; N += r[2]; S += r[1]; B += r[4]
            log.write(" ".join(map(str, r)).replace("\n", "|") + "\n")
            if i % 50 == 49 or i == len(d) - 1:
                dt = time.time() - t0; print(time.strftime("%T"), i + 1, len(d), f"{MB/dt:.0f} MB/s  src {S/1e6:.2f}M tr {N/1e6:.0f}M out {B/1e3:.2f} GB  eta {(len(d)-i-1)*dt/(i+1)/3600:.2f} h", flush=True)
            if i % 50 == 0 and os.statvfs(OUT).f_bavail * os.statvfs(OUT).f_frsize < 90e9:
                print("disk floor reached, stopping"); pool.terminate(); break
    os.remove(OUT + "/ingest.lock")
