"""Do both points of a pair follow the total light? Slope of ln F_A and ln F_B against ln G (EPOCH_PHOTOMETRY, else the sum), medians over nights, bootstrap over visits. Lens: 1 and 1. Star B plus quasar A: B 0. Two quasars: between, with extra scatter."""
import sys; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, os, qsoscene as V
o = pd.read_pickle("data/lensing/qso/scene.pkl"); d = pd.read_csv("data/lensing/qso/img.csv").set_index("source_id"); w = sys.argv[1:]; rg = np.random.default_rng(1)
for r in o[o.name.str.contains("|".join(w).replace("+", r"\+"))].itertuples():
    i = d.loc[r.source_id]; a = np.radians(i.pa); q, s = V.report(r.source_id, i.sep * np.sin(a), i.sep * np.cos(a), i.f, r.name); L = s.lc; f = f"data/cache/epoch/EPOCH_PHOTOMETRY/{r.source_id}.parquet"; x = np.log(L.F1 + L.F2).values; src = "sum"
    if os.path.exists(f):
        p = pd.read_parquet(f)
        if len(p): t = pd.to_numeric(p.g_obs_time, errors="coerce").values; t = t / 365.25 - 7.5 if np.nanmedian(t) < 1e5 else t / 365.25 / 86400e9 - 7.5; m = pd.to_numeric(p.g_mag, errors="coerce").values; k = np.isfinite(t) & np.isfinite(m); j = np.abs(t[k][None] - L.t.values[:, None]).argmin(1); dt = np.abs(t[k][j] - L.t.values); g = -m[k][j] * .921; print("  time match to photometry (days):", np.quantile(dt, [.5, .9]) * 365.25) ; x = np.where(dt < .02, g, np.nan); src = "G photometry"
    y1, y2 = np.log(np.maximum(L.F1, 1)).values, np.log(np.maximum(L.F2, 1)).values; e1, e2 = (L.e1 / L.F1.median()).values, (L.e2 / L.F2.median()).values; ok = np.isfinite(x) & (np.abs(x - np.nanmedian(x)) < 1.5) & (e2 < .25); x, y1, y2, t = x[ok], y1[ok], y2[ok], L.t.values[ok]; e1, e2 = e1[ok], e2[ok]
    def sl(k, y, e): X = np.column_stack([np.ones(len(k)), x[k] - np.median(x)]); ww = np.ones(len(k)); 
    def slope(k, y, e):
        X = np.column_stack([np.ones(len(k)), x[k] - np.median(x)]); ww = 1 / np.hypot(e[k], .04)
        for _ in range(5): b = np.linalg.lstsq(X * ww[:, None], y[k] * ww, rcond=None)[0]; z = (y[k] - X @ b) / np.hypot(e[k], .04); ww = 1 / np.hypot(e[k], .04) / np.sqrt(1 + (z / 2.5) ** 2)
        return b[1]
    G = np.r_[0, np.cumsum(np.diff(t) > 5 / 365.25)]; U = np.unique(G); B = []
    for _ in range(300): k = np.concatenate([np.where(G == u)[0] for u in rg.choice(U, len(U))]); B.append((slope(k, y1, e1), slope(k, y2, e2)))
    k = np.arange(len(x)); B = np.array(B); print(f"{r.name:26s} {src:12s} n {len(x)} groups {len(U)} sep {q['sep']:.0f} share {q['share']:.2f} spread of G {np.std(x):.3f} | slope A {slope(k, y1, e1):.2f} +- {B[:, 0].std():.2f}  B {slope(k, y2, e2):.2f} +- {B[:, 1].std():.2f}")
