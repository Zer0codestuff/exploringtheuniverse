"""All-sky light-curve pass over bulk EpochPhotometry (every source): point-lens bumps in G for stars brighter than GMAX.
Reads source_id, g_obs_time, g_mag only (7% of the volume). Nothing raw is stored.
data/allsky/bump12/<name>.parquet      one row per star that passes the box filter: fit columns of programs/lensing/bump.py plus light curve lists (t, m)
data/allsky/lc/<name>.{s,d}.parquet      compact light curves of all stars with G < 16.1 (see wlc)
data/allsky/bump12/<name>.npy          star counts per 0.5 mag bin from 10 to 19 (exposure): [all, with n >= 25, bump box pass, dip box pass]. cb finite = bump, cd finite = dip (control)
Usage: photpass.py nproc [maxfiles]"""
import os, sys, time, traceback, multiprocessing as mp, concurrent.futures as cf, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R + "/programs/allsky", R + "/programs/lensing"]
import remote, bump
OUT = R + "/data/allsky/bump12"; C = ["source_id", "g_obs_time", "g_mag"]; GMAX = 18.8
CN = "n noise c0 clin cb t0 tE u0 cd dt0 dtE du0 csin f n3".split()

@njit(cache=True)
def box(t, m, sg):
    """Best brightening (sg=1) or fading (sg=-1) window, 0.08 to 1 yr wide: significance, centre, width, mean depth, capped rms outside, noise."""
    n = len(t); md = np.median(m); d = np.abs(np.diff(m)); s = np.sqrt((1.4826 * np.median(d) / 1.41421) ** 2 + .002 ** 2); cs = np.zeros(n + 1); ep = np.zeros(n + 1)
    for i in range(n): cs[i + 1] = cs[i] + min(max(sg * (md - m[i]) / s, -8.), 60.); ep[i + 1] = ep[i] + (1. if i == 0 or t[i] - t[i - 1] > 2. / 365.25 else 0.)
    b = 0.; bi = 0; bj = 0; bw = 0.
    for W in (.08, .2, .5, 1.):
        j = 0
        for i in range(n):
            if j < i: j = i
            while j < n and t[j] - t[i] < W: j += 1
            k = j - i
            if k >= 4 and ep[j] - ep[i + 1] >= 1:
                z = (cs[j] - cs[i]) / np.sqrt(k)
                if z > b and cs[j] - cs[i] > .7 * k: b = z; bi = i; bj = j; bw = W
    if b < 6: return b, 0., 0., 0., 0., s
    tc = .5 * (t[bi] + t[bj - 1]); amp = 0.; x = np.empty(n); nx = 0
    for i in range(bi, bj): amp = max(amp, 0.) + sg * (md - m[i]) / (bj - bi)
    for i in range(n):
        if abs(t[i] - tc) > 1.2 * bw: x[nx] = m[i]; nx += 1
    if nx < 8: return b, tc, bw, amp, 99., s
    mo = np.median(x[:nx]); r = 0.
    for i in range(nx): r += min(((x[i] - mo) / s) ** 2, 25.)
    return b, tc, bw, amp, r / nx, s

@njit(cache=True)
def go(o, t, m, FREQ, GMAX):
    """Rows: 15 fit columns, box significance, median G, for bumps (q=0) and dips (q=1)."""
    N = len(o) - 1; out = np.full((2, N, 17), np.nan); H = np.zeros((4, 18), np.int64)
    for i in range(N):
        x = m[o[i]:o[i + 1]]; k = np.isfinite(x); x = x[k]
        if len(x) < 3: continue
        md = np.median(x)
        if md > GMAX: continue
        h = min(max(int((md - 10) * 2), 0), 17); H[0, h] += 1
        if len(x) < 25: continue
        H[1, h] += 1; y = t[o[i]:o[i + 1]][k]; j = np.argsort(y); y = y[j]; x = x[j]
        for q in range(2):
            sg = 1. - 2 * q; b, tc, bw, amp, ro, s = box(y, x, sg)
            if b < 12 or ro > 2.5: continue
            H[2 + q, h] += 1; out[q, i, :15] = bump.fast_lc(y, x, s, tc, bw, amp, sg, FREQ); out[q, i, 15] = b; out[q, i, 16] = md
    return out, H

def wlc(nm, sid, o, t, m, r2):
    """Compact light curves of every star with median G < 16.1: lc/<name>.s.parquet (source_id, n) and .d.parquet (t in 100 s from J2017.5 + 1e6, m in 0.25 mmag, 65535 = missing)."""
    n = np.diff(o); md = med(o, m); k = md < 16.1; q = np.repeat(k, n); d = OUT[:-6] + "lc/" + nm; T = np.where(np.isfinite(t[q]), t[q], -3.1)
    pq.write_table(pa.table(dict(source_id=sid[o[:-1]][k], n=n[k].astype(np.int32))), d + ".s.parquet", compression="zstd"); v = np.rint(m[q] * 4000); v = np.where(np.isfinite(v) & (v < 65535) & (v > 0), v, 65535).astype(np.uint16)
    pq.write_table(pa.table(dict(t=np.rint(T * 315576.).astype(np.int64).__add__(1000000).astype(np.uint32), m=v)), d + ".d.parquet", compression="zstd", compression_level=6, use_dictionary=False, column_encoding=dict(t="BYTE_STREAM_SPLIT", m="PLAIN"))
@njit(cache=True)
def med(o, m):
    r = np.full(len(o) - 1, np.nan)
    for i in range(len(o) - 1):
        x = m[o[i]:o[i + 1]]; x = x[np.isfinite(x)]
        if len(x) >= 12: r[i] = np.median(x)
    return r

def one(a):
    key, size = a; nm = os.path.basename(key)[len("EpochPhotometry_"):-8]; t0 = time.time()
    try:
        u = remote.CDN + key; f, p = remote.footer(u, size, 1 << 16); sp = remote.spans(p.metadata, C, range(p.metadata.num_row_groups), 1 << 17)
        for x in sp: f.add(x[0], remote.rng(u, *x))
        T = pq.ParquetFile(f).read(columns=C, use_threads=False); g = lambda c: T[c].combine_chunks().to_numpy(zero_copy_only=False)
        sid = g("source_id"); t = g("g_obs_time") / 365.25 - 7.5; m = g("g_mag").astype(float); t1 = time.time(); m[~np.isfinite(t)] = np.nan
        o = np.r_[0, np.where(np.diff(sid))[0] + 1, len(sid)]; r2, H = go(o, t, m, bump.FREQ, GMAX); r = r2[0]; dip = np.isfinite(r2[1][:, 8]) & ~np.isfinite(r[:, 4]); r[dip] = r2[1][dip]
        alt = np.nanmin(r[:, [2, 3, 12]], axis=1, initial=1e9, where=np.isfinite(r[:, [2, 3, 12]])); cb = np.fmin(r[:, 4], r[:, 8]); ok = np.isfinite(r[:, 12]) & (cb < alt - 40) & (cb < 2.5 * r[:, 0])
        k = np.where(ok)[0]; d = {c: r[k, i].astype(np.float32) for i, c in enumerate(CN + ["box", "g"])}
        d = dict(source_id=sid[o[k]], **d, t=[t[o[i]:o[i + 1]].astype(np.float32) for i in k], m=[m[o[i]:o[i + 1]].astype(np.float32) for i in k])
        wlc(nm, sid, o, t, m, r2)
        pq.write_table(pa.table({c: (pa.array(v, pa.list_(pa.float32())) if c in "tm" else pa.array(v)) for c, v in d.items()}), f"{OUT}/{nm}.parquet", compression="zstd"); np.save(f"{OUT}/{nm}.npy", H)
        return nm, int(H[1].sum()), int(H[2].sum() + H[3].sum()), len(k), sum(b - a for a, b in sp) / 1e6, t1 - t0, time.time() - t1, "", f"{key},{sid[0]},{sid[-1]}"
    except Exception: return nm, 0, 0, 0, 0, time.time() - t0, 0, traceback.format_exc()[-400:], ""
def batch(L):
    with cf.ThreadPoolExecutor(int(os.environ.get("THR", 2))) as ex: return list(ex.map(one, L))

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); L_ = OUT[:-6] + "lc"; os.makedirs(L_, exist_ok=True); done = {x[:-4] for x in os.listdir(OUT) if x.endswith(".npy")} & {x[:-10] for x in os.listdir(L_) if x.endswith(".d.parquet")}
    import healpy as hp
    from ingest import absb
    d = pd.read_parquet(R + "/data/allsky/files_phot.parquet"); d["nm"] = d.key.map(lambda k: os.path.basename(k)[len("EpochPhotometry_"):-8]); d = d[~d.nm.isin(done)]; d["b"] = d.key.map(absb)
    d = d.sample(frac=1, random_state=1) if len(sys.argv) > 3 else d.sort_values("b", kind="stable")
    if len(sys.argv) > 2 and int(sys.argv[2]) > 0: d = d.head(int(sys.argv[2]))
    L = list(zip(d.key, d["size"])); print(time.strftime("%F %T"), "todo", len(L), flush=True); T0 = time.time(); S = np.zeros(4); log = open(R + "/data/allsky/photpass.log", "a", buffering=1); ix = open(R + "/data/allsky/phot_index.csv", "a", buffering=1); i = 0      # source_id ranges for phot.fetch
    with mp.get_context("spawn").Pool(int(sys.argv[1]), maxtasksperchild=60) as pool:
        for B in pool.imap_unordered(batch, [L[j:j + 8] for j in range(0, len(L), 8)]):
            for r in B:
                i += 1; S += r[1:5]; log.write(" ".join(map(str, r[:8])).replace("\n", "|") + "\n"); ix.write(r[8] + "\n" * bool(r[8]))
            if i % 96 < 8 or i == len(L): dt = time.time() - T0; print(time.strftime("%T"), i, len(L), f"{S[3]/dt:.0f} MB/s stars {S[0]/1e6:.1f}M box {S[1]/1e3:.0f}k kept {S[2]/1e3:.1f}k eta {(len(L)-i)*dt/i/3600:.2f} h", flush=True)
