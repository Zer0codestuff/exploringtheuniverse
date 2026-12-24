"""Audit, step 2: own fit of the bending factor. 4GM/(c^2 D) / b; passage by passage the pointing terms are projected out. python jaudfit.py"""
import sys, glob, numpy as np, pandas as pd; from scipy.interpolate import BSpline
OUT = "data/lensing/jup"; C2 = 299792458. ** 2; AU = 1.495978707e11; MAS = 206264806.247; K = {1: 4 * 1.26686534e17 / C2 / AU, 2: 4 * 3.7931187e16 / C2 / AU}      # 4GM/c^2 in au, planets without moons
def load():
    d = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(OUT + "/near[0-2].parquet"))], ignore_index=True); d["b"] = np.hypot(d.al, d.ac); d["fov"] = (d.q.values >> 4) & 1
    amp = d.planet.map(K).values / d.D * MAS * 206264.806; d["main"] = amp * d.al / d.b ** 2      # mas; |shift| = K / D / b
    da = d.sn * d.dE + d.cs * d.dN; dc = d.cs * d.dE - d.sn * d.dN; a2, c2 = d.al - da, d.ac + dc; d["inst"] = amp * a2 / (a2 ** 2 + c2 ** 2) - d.main; d["sg"] = np.sqrt(d.s ** 2 + .04 ** 2 + d.ex ** 2 + d.sfit ** 2)
    d = d.sort_values(["planet", "tc"]).reset_index(drop=True); g = (d.tc.diff().fillna(1e9) > 200) | (d.planet != d.planet.shift()); d["pas"] = g.cumsum(); return d
def nuis(t, ac, kn, slope):
    n = max(1, int(round(np.ptp(t) / kn))); k = np.linspace(t.min() - 1e-3, t.max() + 1e-3, n + 1); k = np.r_[[k[0]] * 3, k, [k[-1]] * 3]; B = BSpline.design_matrix(t, k, 3).toarray() if len(t) > n + 3 else np.vander((t - t.mean()) / 60, 2)
    s = ac / 1800; return np.c_[B, s] if slope == 1 else np.c_[B, s, s * (t - t.mean()) / 60, s * ((t - t.mean()) / 60) ** 2]
def fit(d, X, y=None, kn=20., slope=1, nit=3, boot=400, seed=1):
    """X: global columns (n, p). Returns estimate, bootstrap error, formal error, number of passages, kept rows"""
    y = d.y.values if y is None else y; sg = d.sg.values; t, ac, p = d.tc.values, d.ac.values, d.pas.values; e = np.r_[0, np.where(np.diff(p))[0] + 1, len(p)]; ok = np.ones(len(y), bool); q = X.shape[1]; beta = np.zeros(q)
    for it in range(nit + 1):
        N, V, res = [], [], np.zeros(len(y))
        for a, b in zip(e[:-1], e[1:]):
            m = ok[a:b]
            if m.sum() < 25: continue
            i = np.arange(a, b); w = 1 / sg[i]; Z = nuis(t[i], ac[i], kn, slope) * w[:, None]; Q, _ = np.linalg.qr(Z[m]); Xw = X[i] * w[:, None]; yw = y[i] * w; Xp = Xw[m] - Q @ (Q.T @ Xw[m]); yp = yw[m] - Q @ (Q.T @ yw[m]); N.append(Xp.T @ Xp); V.append(Xp.T @ yp)
            r = yw - Xw @ beta; c = np.linalg.lstsq(Z[m], r[m], rcond=None)[0]; res[i] = r - Z @ c
        N, V = np.array(N), np.array(V); beta = np.linalg.solve(N.sum(0), V.sum(0))
        if it == 0: continue
        if it < nit: s = 1.4826 * np.median(abs(res[ok])); ok = abs(res) < 4.5 * max(s, .7)
    rg = np.random.default_rng(seed); B = [np.linalg.lstsq(N[j].sum(0), V[j].sum(0), rcond=None)[0] for j in rg.integers(len(N), size=(boot, len(N)))]; return beta, np.std(B, 0), np.sqrt(np.diag(np.linalg.inv(N.sum(0)))), len(N), ok
def colsA(h): b = h.b.values / 60; return np.c_[h.main, h.inst, 1 / b, 1 / b ** 2, -10 ** (.4 * (np.clip(h.g, 10, 17) - 15)) * h.al / h.b / b ** 2]
def colsB(h): return np.c_[h.main, h.inst, 60 / h.b]
def cutA(d, bm=45): return d[(d.b > bm) & (d.b < 3600) & (d.ac.abs() > 30) & (d.chi0 < 3)].reset_index(drop=True)
def cutB(d, bm=60): return d[(d.b > bm) & (d.b < 2400) & (d.ac.abs() > 35) & (d.chi0 < 4)].reset_index(drop=True)
def show(n, r, j=0): print(f"  {n:34s} factor {1 + r[0][0]:.4f} +- {r[1][0]:.4f} (formal {r[2][0]:.4f})  position {r[0][1]:+.3f} +- {r[1][1]:.3f}  passages {r[3]}  stars {r[4].sum()}", flush=True)
if __name__ == "__main__":
    d = load(); print(len(d), "visits, closest", d.groupby("planet").b.min().to_dict())
    for k, n in ((1, "JUPITER"), (2, "SATURN")):
        x = d[d.planet == k]; print(n, len(x)); A, B = cutA(x), cutB(x); show("A their cuts", fit(A, colsA(A))); show("B my cuts", fit(B, colsB(B), kn=15., slope=2))
