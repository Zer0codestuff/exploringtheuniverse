"""POST HOC checks after unsealing: boot A B (bootstrap of the primary A), misc (split of the lowest bin, chance fraction, narrower samples), rv (radial-velocity test)."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbfit as F, wbtrip as Tr, wb_mock2 as M, wbmodel as W
from wbtrip import D
from numba import njit
def load(): c = pd.read_parquet(D + "wb_open.parquet"); return c[np.isfinite(c.x)]
def fit(c, TB, TT, S): return M.fit(c.x.values, c.psi.values, c.sig.values, c.lg.values, TB, TT, S)


@njit(cache=True)
def vz(u):
    """Line-of-sight and sky velocity in units sqrt(GM/s), and rho."""
    n = len(u); o = np.empty((n, 3))
    for i in range(n):
        e = u[i, 0]; Ma = 2 * np.pi * u[i, 1]; w = 2 * np.pi * u[i, 2]; ci = 2 * u[i, 3] - 1; E = Ma + .85 * e * np.sign(np.sin(Ma))
        for _ in range(60):
            d = (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E)); E -= d
            if abs(d) < 1e-10: break
        r = 1 - e * np.cos(E); k = np.sqrt(1 - e * e); X, Y = np.cos(E) - e, k * np.sin(E); VX, VY = -np.sin(E) / r, k * np.cos(E) / r; c, s = np.cos(w), np.sin(w); q = np.hypot(c * X - s * Y, (s * X + c * Y) * ci); f = np.sqrt(q)
        o[i] = ((s * VX + c * VY) * np.sqrt(1 - ci * ci) * f, np.hypot(c * VX - s * VY, (s * VX + c * VY) * ci) * f, q)
    return o


if __name__ == "__main__":
    st = sys.argv[1]; c = load(); TB = F.binaries(); z = np.load(D + "wbtt_inj.npz"); TT, S = z["T"][1], z["S"][1]; p = c[c.C2]
    if st == "boot":
        o = [fit(p.sample(frac=1, replace=True, random_state=k), TB, TT, S)[0] for k in range(int(sys.argv[2]), int(sys.argv[3]))]; pd.DataFrame([dict(A=r["A"], tA=r["tA"], g0=r["gamma"]) for r in o]).to_parquet(D + f"wb_boot_{sys.argv[2]}.parquet")
    if st == "misc":
        for a, b in ((-11.6, -10.5), (-10.5, -10.25), (-10.25, -10)):
            q = p[p.lg.between(a, b)]; r = F.fit_bin(q.x.values, q.psi.values, q.sig.values, TB[0], TT[0], M.FC[0]); print("lg %.2f..%.2f n %d gamma %.3f [%.3f, %.3f] f3 %.2f" % (a, b, len(q), r["gamma"], r["lo"], r["hi"], r["f3"]))
        for f in (0, .007, .03): M.FC = (f,) + M.FC[1:]; r = fit(p, TB, TT, S)[0]; print("chance fraction %.3f: A %.2f [%.2f, %.2f]" % (f, r["A"], r["Alo"], r["Ahi"]))
        k = [np.mean(p.x[(p.lg >= a) & (p.lg < b)] > 1.6) for a, b in zip(F.GB[:-1], F.GB[1:])]; j = c[c.ep & ~c.C2]; print("fraction x > 1.6: accepted", np.round(k, 4), "rejected", np.round([np.mean(j.x[(j.lg >= a) & (j.lg < b)] > 1.6) for a, b in zip(F.GB[:-1], F.GB[1:])], 4))
        for n, a in (("accepted", p), ("rejected", j)): print(n, "median x", np.round([a.x[(a.lg >= u) & (a.lg < v)].median() for u, v in zip(F.GB[:-1], F.GB[1:])], 3))
    if st == "rv":
        # RV2 - RV1 along the line of sight; the spectral-type dependent zero point (gravitational redshift, convective shift, templates) is fitted on pairs above 1e-8.5
        e = np.hypot(p.radial_velocity_error1, p.radial_velocity_error2); q = p[(e < .5) & (p.radial_velocity1.notna()) & (p.radial_velocity2.notna())].copy(); q["e"] = np.hypot(e[q.index], .10); q["dv"] = q.radial_velocity2 - q.radial_velocity1
        rng = np.random.default_rng(4); u = rng.uniform(0, 1, (400000, 5)); u[:, 0] = np.where(rng.random(len(u)) < .15, .7 * u[:, 4], u[:, 0] ** (1 / 3.2) * .9999); o = vz(u); y0 = {}
        for b in range(5): y0[b] = np.abs(o[rng.random(len(o)) < (o[:, 2] / 2) ** F.BETA[b], 0])[:4000]
        X = lambda d: np.c_[np.ones(len(d)), d.M1 - d.M2, d.M1 - .9, (d.M1 - .9) ** 2]; k = q.lg > -8.5; cc = np.zeros(4); w = np.ones(k.sum())
        for _ in range(30): A = X(q[k]); s2 = q.e[k] ** 2 + (.45 * q.vc[k]) ** 2; r = q.dv[k] - A @ cc; w = 1 / s2 / (1 + r ** 2 / s2 / 6); cc = np.linalg.solve(A.T @ (A * w.values[:, None]), A.T @ (w * q.dv[k]))
        q["r"] = q.dv - X(q) @ cc; print("zero-point coefficients (1, M1-M2, M1-0.9, ^2) km/s", cc.round(3)); G = np.r_[np.arange(0, 3.01, .1)]; Q = np.linspace(0, .5, 26)
        for bs in ((0,), (1,), (2,), (3,), (4,), (0, 1)):
            L = np.zeros((len(G), len(Q)))
            for b in bs:
                d = q[(q.lg >= F.GB[b]) & (q.lg < F.GB[b + 1])]; r, ee, vc = (d[x].values[:, None] for x in ("r", "e", "vc")); out = np.exp(-.5 * (r / 8) ** 2) / 8
                for i, g in enumerate(G): v = np.r_[y0[b], -y0[b]][None, ::4] * np.sqrt(g) * vc; pb = (np.exp(-.5 * ((r - v) / ee) ** 2) / ee).mean(1, keepdims=True); L[i] += np.log((1 - Q) * pb + Q * out).sum(0)
            P = np.exp(L - L.max()).sum(1); P /= P.sum(); cd = np.cumsum(P) - P / 2; n = sum(((q.lg >= F.GB[b]) & (q.lg < F.GB[b + 1])).sum() for b in bs); print("bins", bs, "n", n, "gamma_RV %.2f [%.2f, %.2f]" % tuple(np.interp([.5, .16, .84], cd, G)))
