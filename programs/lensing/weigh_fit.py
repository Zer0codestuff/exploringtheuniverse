"""Lens masses from DR4 epochs: weigh_fit.py n [rank file] [out]. For the n best pairs of the forecast: fetch epochs of the background star, merge transits to visits, fit 5 astrometric terms plus the lens mass (linear).
Columns: M, eM for the standard smallest separation and for 1.4, 2 and 3 times it (M14, M20, M30); B, eB = same fit with the shift turned by 90 degrees (null, lensing gives 0); R = path run backwards in time (null)."""
import sys, os, numpy as np, pandas as pd
import weigh as W
from gdr4 import epochs
def visits(b):
    """merge transits less than 0.3 d apart with scan angles within 6 degrees"""
    b = b.sort_values("t"); g = np.r_[0, np.cumsum((np.diff(b.t) * 365.25 > .3) | (np.abs(np.angle(np.exp(1j * np.diff(b.th)))) > .1))]; p = 1 / (b.s ** 2 + .03 ** 2); z = {k: (b[k] * p).groupby(g).sum() / p.groupby(g).sum() for k in ("t", "w", "fw")}; z["th"] = b.groupby(g).th.first() + ((b.th - b.groupby(g).th.transform("first")) * p).groupby(g).sum() / p.groupby(g).sum(); z["s"] = p.groupby(g).sum() ** -.5; return pd.DataFrame(z)
def solve(X, y, s, clip=5.):
    k = np.ones(len(y), bool); j = 0.
    for it in range(4):
        for _ in range(25):
            w = 1 / np.hypot(s, j); q, R = np.linalg.qr(X[k] * w[k, None]); r = y[k] * w[k]; r = r - q @ (q.T @ r); c = r @ r / max(k.sum() - X.shape[1], 1)
            if abs(c - 1) < .01 or (j == 0 and c < 1): break
            j = np.sqrt(max(j * j + (c - 1) * np.median(np.hypot(s, j)[k]) ** 2 * .7, 0.))
        b = np.linalg.solve(R, q.T @ (y[k] * w[k])); res = (y - X @ b) * w; n = np.abs(res) < clip
        if (n == k).all(): break
        k = n
    C = np.linalg.inv(R.T @ R); return b, np.sqrt(np.diag(C)), j, k, res
def design(p, v, turn=False, rev=None):
    """p: one-row frame. Five terms and the shift for unit mass; also |D| in mas."""
    t = v.t.values; S, C = np.sin(v.th.values), np.cos(v.th.values); pE, pN = W.factors(p, t); tt = t if rev is None else 2 * rev - t; DE, DN = W.path(p, tt, pE, pN); DE, DN = DE[0], DN[0]; r2 = DE ** 2 + DN ** 2; k = W.K * (p.l_parallax.iloc[0] - np.nan_to_num(p.splx.iloc[0])); E, N = (-DN, DE) if turn else (DE, DN)
    return np.column_stack([S, C, v.fw.values, S * t, C * t, -k * (E * S + N * C) / r2]), np.sqrt(r2)
def one(p, keep=False):
    b = epochs.load(int(p.sid.iloc[0])); o = dict(lid=p.lid.iloc[0], sid=p.sid.iloc[0])
    if len(b) < 12: return o
    v = visits(b); c = W.cut(p)[0]; X, r = design(p, v); o["nv0"] = len(v); o["rmin"] = r.min()
    for nm, f in (("", 1.), ("14", 1.4), ("20", 2.), ("30", 3.)):
        k = r > c * f
        if k.sum() < 10: continue
        q, e, j, u, res = solve(X[k], v.w.values[k], v.s.values[k]); o["M" + nm], o["eM" + nm] = q[5], e[5]
        if nm == "": o |= dict(nv=int(u.sum()), jit=j, smed=np.median(v.s), used_rmin=r[k].min()); vk = v[k]
    k = r > c
    if k.sum() >= 10:
        q, e = solve(design(p, vk, turn=True)[0], vk.w.values, vk.s.values)[:2]; o["B"], o["eB"] = q[5], e[5]; Xr, rr = design(p, vk, rev=float(p.tmin.iloc[0]) + (.8 if p.tmin.iloc[0] < 0 else -.8)); 
        if rr.min() > c * .7: q, e = solve(Xr, vk.w.values, vk.s.values)[:2]; o["R"], o["eR"] = q[5], e[5]
    return (o, v, X, r) if keep else o
if __name__ == "__main__":
    n = int(sys.argv[1]); d = pd.read_parquet(sys.argv[2] if len(sys.argv) > 2 else W.O + "/rank.parquet").head(n); epochs.fetch(d.sid.astype("int64").unique().tolist(), chunk=10, retries=8, verbose=True); R = []
    for i in range(len(d)):
        try: R.append(one(d.iloc[[i]]))
        except Exception as e: print(d.sid.iloc[i], repr(e)[:150])
    f = d.merge(pd.DataFrame(R), on=["lid", "sid"]); f.to_parquet(sys.argv[3] if len(sys.argv) > 3 else W.O + "/fit.parquet"); g = f[f.eM.notna()]; print(len(g), "fitted; per-transit error check: median ratio of real to forecast mass error %.2f" % (g.eM / g.eMf).median())
