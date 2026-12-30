"""Pilot of round 12 (distances of globular clusters from motion alone): the SAME giants give the spread of speeds (km/s) and of sky motions (mas/yr). D = s_los / (4.74 s_sky), no parallax, no candle.
Rules set before the first run (12-29): members by place and sky motion as in stars.parquet, speed within 3.5 sigma of the cluster (iterated, start from the published speed), speed error < 2 km/s, sky errors < 1/3 of the expected spread, ruwe < 1.4, no blends (ipd_frac_multi_peak < 5), at least 60 stars; mean motion with a linear gradient over the sky (rotation, perspective) free in all three directions."""
import numpy as np, pandas as pd, sys; from scipy.optimize import minimize
s = pd.read_parquet("data/clusters/stars.parquet"); s = s[s.mem & s.radial_velocity.notna() & (s.radial_velocity_error < 2) & (s.ruwe < 1.4) & (s.ipd_frac_multi_peak < 5)]
def fit(v, e, X, k):
    """spread about a plane in x, y; Gaussian with the error of each star"""
    S = max(v[k].std(), .01)
    for _ in range(60):
        w = 1 / (S * S + e[k]**2); b = np.linalg.solve((X[k] * w[:, None]).T @ X[k], (X[k] * w[:, None]).T @ v[k]); r = v[k] - X[k] @ b; n = k.sum() - 3; S1 = np.sqrt(max((w * w * (r * r * k.sum() / n - e[k]**2)).sum() / (w * w).sum(), 1e-8))
        if abs(S1 - S) < 1e-5 * S: break
        S = S1
    w = 1 / (S * S + e[k]**2); return S, 1 / np.sqrt(2 * (w * w).sum()) / S**2, v - X @ b          # spread, its RELATIVE error, residuals
def RT(g, F, E, k):
    """spread of the sky motion towards and away from the centre against the spread around it: 1 if stars move alike in all directions"""
    r = np.hypot(g.x, g.y).values; ux, uy = g.x.values / r, g.y.values / r; a, b = F[1][2], F[2][2]; e = np.hypot(E[1], E[2]) / 1.414; vR, vT = a * ux + b * uy, -a * uy + b * ux; f = lambda v, q: np.sqrt(np.mean(v[q]**2 - e[q]**2)); o = dict(RT=f(vR, k) / f(vT, k), eRT=1 / np.sqrt(k.sum())); m = np.median(g.rrh[k]); los = F[0][2]; el = E[0]
    for nm, q in (("in", k & (g.rrh.values < m)), ("out", k & (g.rrh.values >= m))): o["d" + nm] = np.log(np.sqrt(np.mean(los[q]**2 - el[q]**2)) / 4.74047 / np.sqrt((f(vR, q)**2 + f(vT, q)**2) / 2) / g.D.iloc[0]); o["RT" + nm] = f(vR, q) / f(vT, q)
    return o
def one(g, scale=1., D0=None, n0=60):
    D0 = g.D.iloc[0]; e0 = g.sig0.iloc[0] / 4.74047 / D0; g = g[(np.maximum(g.pmra_error, g.pmdec_error) < e0 / 3)]; g = g[np.abs(g.drv) < 3.5 * np.hypot(g.sig0, 2) + 5]
    if len(g) < n0: return None
    X = np.c_[np.ones(len(g)), (g.x - g.x.mean()) / g.x.std(), (g.y - g.y.mean()) / g.y.std()]; V = [g[c].values.astype(float) for c in ("radial_velocity", "pmra", "pmdec")]; E = [g.radial_velocity_error.values.astype(float), g.pmra_error.values * scale, g.pmdec_error.values * scale]; k = np.ones(len(g), bool)
    for _ in range(12):
        F = [fit(v, e, X, k) for v, e in zip(V, E)]; q = np.all([np.abs(f[2]) < 3.5 * np.hypot(f[0], e) for f, e in zip(F, E)], 0)
        if (q == k).all(): break
        k = q
    sp = np.sqrt((F[1][0]**2 + F[2][0]**2) / 2); ep = np.hypot(F[1][1] * F[1][0]**2, F[2][1] * F[2][0]**2) / 2 / sp**2; D = F[0][0] / 4.74047 / sp; return dict(n=k.sum(), out=(~k).sum(), slos=F[0][0], ra_dec=F[1][0] / F[2][0], epm=np.median(E[1]) / sp, D0=D0, D=D, e=D * np.hypot(F[0][1], ep), rel=np.hypot(F[0][1], ep), rrh=g.rrh.median(), ssky=sp, elos=F[0][1], esky=ep, rr=g.r.values[k], **RT(g, F, E, k))
if __name__ == "__main__":
    for sc in (1., 1.3):
        R = pd.DataFrame({n: r for n, g in s.groupby("cluster") for r in [one(g, sc)] if r and not r.pop('rr') is None}).T.astype(float); R["d"] = np.log(R.D / R.D0); w = 1 / R.rel**2; m = (w * R.d).sum() / w.sum(); print("errors of sky motion x %.1f: %d clusters, %d stars, mean ln(D/D published) %+.4f, formal error %.4f, chi2 per number %.2f (published errors not included), median %+.3f" % (sc, len(R), R.n.sum(), m, w.sum()**-.5, (w * (R.d - m)**2).sum() / (len(R) - 1), R.d.median()))
        if sc == 1: print("inner half of the stars: median %.3f, outer half %.3f; in-out over around: all %.3f +- %.3f, inner %.3f, outer %.3f" % (np.average(R.din, weights=R.n), np.average(R.dout, weights=R.n), np.average(R.RT, weights=R.n), 1 / np.sqrt(R.n.sum()), np.average(R.RTin, weights=R.n), np.average(R.RTout, weights=R.n)))
        if sc == 1: R.to_csv("data/clusters/r13/kdist_pilot.csv"); print(R.sort_values("n", ascending=False).round(3).to_string())
