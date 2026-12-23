"""Goal F: masses of both stars of the resolved pairs of white dwarfs (240 to 1,500 AU), from G, BP, RP and parallax with hydrogen models: comparison for the total masses"""
import sys; sys.path[:0] = ["programs/dynamics", "."]
import numpy as np, pandas as pd, glob, dwdmass as W; from gdr4 import tap
import subprocess; subprocess.run([sys.executable, "programs/dynamics/dwdwide.py", "all"], capture_output=True); p = pd.read_parquet(W.D + "widepairs.parquet"); p = p[p.sep.between(120, 1500) & (1200 / p.plx < p.sep)]; print(len(p), "pairs", list(p.columns))
s = pd.concat([pd.read_parquet(f, columns=["source_id", "ra", "dec", "parallax", "phot_g_mean_mag", "bp_rp"]) for f in sorted(glob.glob("data/dynamics/hw/s5/*.parquet"))]).drop_duplicates("source_id")
m = np.linspace(.2, 1.3, 111); lt = np.log10(np.geomspace(3500, 60000, 420)); M, L = [x.ravel() for x in np.meshgrid(m, lt)]; T = W.comp(M, L, np.zeros(len(M), int))[0]; j = [list(W.COL).index(b) for b in ("G", "BP", "RP")]; R = []
S = s.set_index("source_id")
from scipy.spatial import cKDTree
u = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
A = S.reindex(p.source_id); tr = cKDTree(u(S.ra.values, S.dec.values)); I = tr.query_ball_point(u(A.ra.values, A.dec.values), np.radians((p.th.values + .02) / 3600)); PR = []
for r, i in zip(p.itertuples(), I):
    t = S.iloc[i]; t = t[((t.phot_g_mean_mag - r.G2).abs() < 1e-3) & (t.index != r.source_id)]
    if len(t) == 1 and r.source_id in S.index: PR.append((r, t.index[0]))
ids = sorted({x[0].source_id for x in PR} | {x[1] for x in PR}); print(len(PR), "matched", flush=True); q = pd.concat([tap.tap("select source_id, phot_g_mean_mag as g, phot_bp_mean_mag as bp, phot_rp_mean_mag as rp from gaiadr4.gaia_source where source_id in (%s)" % ",".join(map(str, ids[i:i + 100]))) for i in range(0, len(ids), 100)]).set_index("source_id")
for r, i2 in PR:
    v = []
    for i in (r.source_id, i2):
        x = q.loc[i][["g", "bp", "rp"]].values.astype(float) + 5 * np.log10(r.plx / 100); c = (((T[:, j] - x) / [.02, .04, .04])**2).sum(1); k = np.nanargmin(np.where(np.isfinite(c), c, np.inf)); v += [M[k], 10**L[k], c[k], 10**(T[k, W.JA] - 9)]
    R.append([r.source_id, i2, r.sep, r.plx, r.dG] + v)
R = pd.DataFrame(R, columns="source_id companion_id sep plx dG m1 T1 c1 t1 m2 T2 c2 t2".split()); R.to_parquet(W.D + "widemass.parquet"); k = (R.c1 < 25) & (R.c2 < 25) & R.m1.between(.25, 1.29) & R.m2.between(.25, 1.29); R = R[k]; M = R.m1 + R.m2; print(len(R), "with good fits; total mass", M.quantile([.05, .16, .5, .84, .95]).round(2).to_dict(), "above 1.38:", (M > 1.38).mean().round(2), "q", (np.minimum(R.m1, R.m2) / np.maximum(R.m1, R.m2)).median().round(2), "m each", np.median(np.r_[R.m1, R.m2]).round(2), "below 0.47:", (np.r_[R.m1, R.m2] < .47).mean().round(2))
