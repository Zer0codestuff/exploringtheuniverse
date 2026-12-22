"""B0: orbits of 15 to 2000 d in the DR4 epoch velocities of cluster and field giants; one code path for data, visit sign flips and injected orbits.
Epochs: valid ones plus those invalid only through bit 9 (outlier probability; Blomme+ 2026: about 6 of 7 are good), errors > 40 km/s and |v - median| > 150 km/s dropped, averaged per visit (0.4 d), errors with floor 0.3 km/s.
Statistic: T = (n - 5) ln(chi2 constant / chi2 best sinusoid), P 15 to 2000 d, clipping at 5 sigma around the better model.
rvorb.py nproc nflip ninj -> data/clusters/rvorb.parquet"""
import sys, os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from numba import njit
FR = np.arange(1 / 2000, 1 / 15, 1 / 9000)
@njit(cache=True)
def pgram(t, y, w, F):
    n = len(t); W = w.sum(); ym = (w * y).sum() / W; c0 = (w * (y - ym) ** 2).sum(); b = c0; bi = 0; o = np.zeros(3)
    for i in range(len(F)):
        p = 2 * np.pi * F[i]; C = S = CC = SS = CS = YC = YS = 0.
        for j in range(n): a = p * t[j]; c = np.cos(a); s = np.sin(a); q = w[j]; C += q * c; S += q * s; CC += q * c * c; SS += q * s * s; CS += q * c * s; YC += q * (y[j] - ym) * c; YS += q * (y[j] - ym) * s
        CC -= C * C / W; SS -= S * S / W; CS -= C * S / W; D = CC * SS - CS * CS
        if D < 1e-3 * CC * SS + 1e-12: continue
        A = (YC * SS - YS * CS) / D; B = (YS * CC - YC * CS) / D; c = c0 - A * YC - B * YS
        if c < b: b = c; bi = i; o[0] = A; o[1] = B; o[2] = ym - (A * C + B * S) / W
    return c0, b, bi, o
def visits(t, v, e, s):
    o = np.argsort(t); t, v, e, s = t[o], v[o], np.hypot(e[o], .3), s[o]; k = np.abs(v - np.median(v)) < 150; t, v, e, s = t[k], v[k], e[k], s[k]
    if len(t) < 6: return None
    b = np.r_[0, np.cumsum(np.diff(t) > .4)]; w = 1 / e ** 2; W = np.bincount(b, w); return np.bincount(b, w * t) / W, np.bincount(b, w * v) / W, 1 / np.sqrt(W)
def test(t, y, e):
    k = np.ones(len(t), bool); w = 1 / e ** 2
    for it in range(5):
        c0, c, i, o = pgram(t[k], y[k], w[k], FR); f = FR[i]; r = y - o[2] - o[0] * np.cos(2 * np.pi * f * t) - o[1] * np.sin(2 * np.pi * f * t) if c < .6 * c0 else y - np.median(y[k]); sc = max(1, 1.4826 * np.median(np.abs(r[k] / e[k]))); q = np.abs(r / e) < 5 * sc
        if (q == k).all() or q.sum() < 7: break
        k = q
    n = k.sum(); ph = np.sort((t[k] * f) % 1); return dict(n=n, nout=len(t) - n, T=(n - 5) * np.log(c0 / c), P=1 / f, K=np.hypot(o[0], o[1]), s0=c0 / (n - 1), s1=c / max(n - 5, 1), gap=max(np.diff(ph).max(), 1 - ph[-1] + ph[0]), me=np.median(e[k]))
def orbit(t, P, e, M2, si, om, ph):
    M = 2 * np.pi * (t / P + ph) % (2 * np.pi); E = M + e * np.sin(M)
    for _ in range(40): E = E - np.clip((E - e * np.sin(E) - M) / (1 - e * np.cos(E)), -1, 1)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); K = 29.785 * M2 * si / (.8 + M2) ** (2 / 3) / (P / 365.25) ** (1 / 3) / np.sqrt(1 - e * e); return K * (np.cos(nu + om) + e * np.cos(om)), K
def job(a):
    sid, t, v, e, s, nf, ni = a; z = visits(t, v, e, s)
    if z is None or len(z[0]) < 8: return []
    tv, y, ev = z; R = [dict(source_id=sid, kind="data", **test(tv, y, ev))]; r = np.random.default_rng(int(sid) % 999999893); m = np.sum(y / ev ** 2) / np.sum(1 / ev ** 2)
    for _ in range(nf): R.append(dict(source_id=sid, kind="flip", **test(tv, m + (y - m) * r.choice([-1, 1], len(y)), ev)))
    if R[0]["T"] < 12:
        for _ in range(ni):
            P = np.exp(r.uniform(np.log(15), np.log(2000))); ee = r.uniform(0, .95) if P > 100 else r.uniform(0, .5); M2 = r.uniform(.1, .8); si = np.sqrt(1 - r.uniform() ** 2); d, K = orbit(t, P, ee, M2, si, r.uniform(0, 6.2832), r.uniform()); z = visits(t, v + d, e, s)
            if z is None or len(z[0]) < 8: R.append(dict(source_id=sid, kind="inj", iP=P, iM2=M2, iK=K, ie=ee, T=0, P=1, n=0, K=0, s1=9, gap=1)); continue
            R.append(dict(source_id=sid, kind="inj", iP=P, iM2=M2, iK=K, ie=ee, **test(*z)))
    return R
if __name__ == "__main__":
    npr, nf, ni = map(int, sys.argv[1:4]); d = pd.read_parquet("data/clusters/rvep.parquet", columns=["source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "radial_velocity", "radial_velocity_error", "obs_time_rv", "obs_time_bary_corr"]); d = d[d.radial_velocity.notna() & (d.rv_validity_flag | (d.rv_invalid_reason == 512)) & (d.radial_velocity_error < 40)]
    d["t"] = d.obs_time_rv + d.obs_time_bary_corr / 8.64e13; p = pd.read_parquet("data/clusters/props.parquet"); p = p[(p.MG0 > -3) & p.bp_rp.between(.6, 2.6) & p.D.between(2.2, 9.5) & ((p.cluster != "FIELD") | (p.vt > 200))]; d = d[d.source_id.isin(p.source_id)].sort_values("source_id"); g = [(i, x.t.values, x.radial_velocity.values.astype(float), x.radial_velocity_error.values.astype(float), x.rv_validity_flag.values, nf, ni) for i, x in d.groupby("source_id") if len(x) >= 8]; del d; print(len(g), "stars", flush=True); L = []
    with ProcessPoolExecutor(npr) as ex:
        for b in range(0, len(g), 8000): L.append(pd.DataFrame([x for r in ex.map(job, g[b:b + 8000], chunksize=50) for x in r])); print(b, flush=True)
    pd.concat(L).to_parquet("data/clusters/rvorb.parquet"); print("done")
