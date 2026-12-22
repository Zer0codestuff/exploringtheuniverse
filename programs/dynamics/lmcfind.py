"""Rank the blue stars around the LMC and its mirror field by likelihood ratio (left the LMC centre / local halo background)."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcnear as N
from sklearn.mixture import GaussianMixture
d = pd.concat([N.load("lmc"), N.load("mir")], ignore_index=True); Gm = d.phot_g_mean_mag
SMC = np.hypot((d.ra - 13.2) * np.cos(np.radians(-72.8)), d.dec + 72.8)
d["vr"] = np.hypot(d.rr - d.sr, d.rt - d.st)
d["ok"] = (d.bp_rp < 0.03) & (d.bp_rp > -.5) & Gm.between(12.5, 19.5) & (d.ruwe < 1.4) & (d.ipd_frac_multi_peak < 10) & (d.parallax + .03 < 3 * d.parallax_error) & d.th.between(4, 31) & (d.vr > 1.) & (d.visibility_periods_used > 12) & (d.ep < .25) & ~((d.field == "lmc") & (SMC < 6))
q = d[d.ok].copy(); print(q.groupby(["field", pd.cut(q.th, [4, 10, 15, 20, 25, 31])]).size().unstack().to_string())
def bg(q):
    m = q[q.field == "mir"]; C = lambda x: np.c_[x.ml, x.mb, (x.phot_g_mean_mag - 18) * .7, x.bp_rp * 8]; g = GaussianMixture(8, random_state=1, reg_covar=.02).fit(C(m)); g2 = GaussianMixture(8, random_state=1); g2.weights_, g2.means_, g2.covariances_ = g.weights_, g.means_[:, 2:], g.covariances_[:, 2:, 2:]
    g2.precisions_cholesky_ = np.linalg.cholesky(np.linalg.inv(g2.covariances_)); return np.exp(g.score_samples(C(q)) - g2.score_samples(C(q)[:, 2:]))
q["B"] = bg(q) + 1e-4; q["S"] = N.like(q); q["LR"] = q.S / q.B; q.to_parquet("data/dynamics/lmc/find.parquet")
for t in (1, 3, 10, 30, 100): print("LR >", t, {f: int(((q.LR > t) & (q.field == f)).sum()) for f in ("lmc", "mir")})
z = q[(q.LR > 10)].sort_values("LR", ascending=False); pd.set_option("display.width", 250); print(z[["field", "source_id", "ra", "dec", "th", "phot_g_mean_mag", "bp_rp", "teff", "logg", "parallax", "parallax_error", "rr", "rt", "sr", "st", "ep", "ruwe", "S", "B", "LR"]].head(45).round(3).to_string())
