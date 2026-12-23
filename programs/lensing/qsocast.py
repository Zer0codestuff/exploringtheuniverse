"""Forecast: sensitivity to a hidden second quasar, from real scans (cached epochs), DR4 errors and DR4 flicker amplitudes.
Pair: separation D (mas), light share q of the second one, both flicker independently (damped random walk, observed tau = 200 d (1+z)), rms s from the measured distribution of single quasars.
Statistics: ruwe (single-star chi2 of the CCDs), excess noise along one direction from visits (position only), and shift linear in flux (epochs)."""
import sys, glob, os; sys.path.insert(0, "."); sys.path.insert(0, "programs/lensing"); import numpy as np, pandas as pd; from gdr4 import epochs, tap
rg = np.random.default_rng(3); S = pd.read_parquet("data/lensing/qso/S.parquet"); P = []
for f in sorted(glob.glob("data/cache/epoch/EPOCH_ASTROMETRY/*.parquet"))[::17]:
    try: b = epochs.load(int(os.path.basename(f)[:-8]))
    except Exception: continue
    if 30 < len(b) < 110: P.append((b.t.values, b.th.values, b.fw.values))
    if len(P) == 220: break
unit = np.median([np.linalg.inv((X := np.column_stack([np.sin(h), np.cos(h), f, t * np.sin(h), t * np.cos(h)])).T @ X)[2, 2] ** .5 for t, h, f in P]); nm = np.median([len(p[0]) for p in P])
S["b"] = np.round(S.G * 2) / 2; sg = S.groupby("b").parallax_error.median() / unit * (S.groupby("b").matched_transits.median() / nm) ** .5
print("patterns", len(P), "visits", nm); print("error of one visit (mas):", sg[(sg.index >= 16)].round(3).to_dict())
va = {b: x.fractional_variability_g.dropna().values for b, x in S.groupby("b")}
print("flicker rms, 10/50/90%:", {b: np.quantile(v, [.1, .5, .9]).round(3).tolist() for b, v in va.items() if len(v) > 100})
def drw(t, tau):
    o = np.argsort(t); x = np.empty(len(t)); y = 0; u = t[o]
    for i in range(len(u)): r = np.exp(-(u[i] - u[i - 1]) / tau) if i else 0; y = r * y + np.sqrt(1 - r * r) * rg.normal(); x[o[i]] = y
    return x
def run(b, D, n=300, q=None, s=None):
    R = []
    for _ in range(n):
        t, h, f = P[rg.integers(len(P))]; qq = q or 1 / (1 + 10 ** (.4 * rg.uniform(0, 2.5))); z = rg.uniform(1, 2.5); tau = 200 * (1 + z) / 365.25; ss = rg.choice(va[b], 2) if s is None else [s, s]
        a, c = (np.exp(ss[i] * drw(t, tau) - ss[i] ** 2 / 2) for i in (0, 1)); F = (1 - qq) * a + qq * c; x = qq * c / F; pa = rg.uniform(0, 6.283); sv = sg[b]
        A = np.column_stack([np.sin(h), np.cos(h), f, t * np.sin(h), t * np.cos(h)]); Q, _ = np.linalg.qr(A); pr = lambda v: v - Q @ (Q.T @ v); sh = pr(D * x * np.cos(h - pa)) / sv; e = pr(rg.normal(size=len(t)))
        m = F / F.mean() - 1; M = np.column_stack([pr(np.sin(h) * m), pr(np.cos(h) * m)]); d = sh + e; be = np.linalg.lstsq(M, d, rcond=None)[0]; dof = len(t) - 5
        # ruwe: 9 CCDs per visit, chi2 = sum over CCDs, coherent shift
        R.append((np.sqrt(1 + (d @ d - dof) / dof / 9), (d @ d - dof) / np.sqrt(2 * dof), d @ (M @ be), ((sh * sv) ** 2).mean() ** .5))
    return np.array(R)
C = S[S.G < 20].groupby("b").size(); out = []
for b in (17., 17.5, 18., 18.5, 19., 19.5, 20.):
    for D in (3, 5, 10, 20, 30, 50, 80, 120, 180):
        r = run(b, D); out.append((b, D, np.median(r[:, 3]), *(np.mean(r[:, 0] > v) for v in (1.12, 1.2)), np.mean(r[:, 1] > 6), np.mean(r[:, 2] > 30), np.mean((r[:, 1] > 6) | (r[:, 2] > 30))))
o = pd.DataFrame(out, columns="G D shift ruwe112 ruwe120 excess6 flux30 epochs".split()); o.to_csv("data/lensing/qso/forecast.csv", index=False)
for c in ("shift", "ruwe112", "ruwe120", "excess6", "flux30", "epochs"): print(c); print(o.pivot(index="G", columns="D", values=c).round(2).to_string())
o["n"] = o.G.map(C); print("equivalent number of quasars searched"); print(o.assign(**{c: o[c] * o.n for c in ("ruwe112", "ruwe120", "excess6", "flux30", "epochs")}).groupby("D")[["ruwe112", "ruwe120", "excess6", "flux30", "epochs"]].sum().round(0).to_string())
