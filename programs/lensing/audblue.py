"""AUDIT, own test of the dropped 'too blue' stars: solve for the TRUE mass and the cooling age of the white dwarf of every counted star from two measured numbers, pull and blue excess (own estimate of the excess from the 60 nearest quiet dwarfs)."""
import numpy as np, pandas as pd, warnings; warnings.simplefilter("ignore"); N = "nodes/stars-cut-short-missing-at-1-au/"; O = "data/lensing/audcut/"
from scipy.interpolate import RegularGridInterpolator as RG; from scipy.spatial import cKDTree
m = pd.read_parquet(O + "mine.parquet"); t = pd.read_csv(N + "companions.csv").set_index("source_id"); q = pd.read_csv(N + "quiet_red_dwarfs.csv.gz"); c = pd.read_csv(N + "cooling.csv.gz"); print(c.groupby("mass").log_age.agg(["min", "max", "size"]).T.to_string()); print(len(q))
f = lambda RP, K, J, H, plx: np.c_[(RP - K) / .10, (K + 5 * np.log10(plx) - 10) / .25, (J - K) / .05, (H - K) / .05]
X = f(q.RP, q.K, q.J, q.H, q.parallax); T = cKDTree(X); col = (q.BP - q.RP).values
def blue(RP, BP, K, J, H, plx, skip=0): d, i = T.query(f(RP, K, J, H, plx), 60 + skip); i = i[:, skip:]; return (BP - RP) - np.median(col[i], 1)
r = blue(q.RP, q.BP, q.K, q.J, q.H, q.parallax, 1); s0 = 1.4826 * np.median(np.abs(r)); print("quiet dwarfs: scatter of the own excess", s0.round(3), "share below -0.10:", (r < -.1).mean().round(4))
m["myblue"] = blue(m.rp, m.bp, m.k, m.j_m, m.h_m, m.parallax); m["blue"] = t.blue.reindex(m.source_id).values; k = m.blue.notna(); print("own against theirs: median difference, scatter", (m.myblue - m.blue)[k].median().round(3), (1.4826 * (m.myblue - m.blue)[k].abs().median()).round(3))
edge = lambda M: np.maximum(.30, np.interp(M, [.44, .48], [.283, .334])); L = (m.m2 > edge(m.M)) & (m.m2 < .47); W = m.m2.between(.52, .75)
for nm, b in (("theirs", m.blue), ("own", m.myblue)): print(nm, "cut at -0.10: light", (L & (b > -.1)).sum(), "ordinary", (W & (b > -.1)).sum(), "| dropped light", (L & (b <= -.1)).sum(), "dropped ordinary", (W & (b <= -.1)).sum())
# true mass from pull and excess
ms, la = np.unique(c.mass), np.unique(c.log_age); F = RG((ms, la), c[["G", "BP", "RP"]].values.reshape(len(ms), len(la), 3)); mg, lg = np.meshgrid(np.arange(max(.2, ms.min()), 1.2, .005), np.linspace(la.min(), la.max(), 160), indexing="ij"); A = F(np.stack([mg, lg], -1)); R = []
for x in m[(m.m2 > .28) & (m.m2 < .80)].itertuples():
    mod = 5 * np.log10(x.parallax) - 10; w = 10 ** (-.4 * (A - np.array([x.gmag, x.bp, x.rp]) - 0 + 0 - mod * -1 * -1)); g, b, rr = w[..., 0], w[..., 1], w[..., 2]      # white dwarf light over total light, G BP RP
    ok = np.maximum.reduce([g, b, rr]) < .9; l = g; p = np.abs(mg / (mg + x.M) - l) * (mg + x.M) ** (1 / 3); de = 2.5 * np.log10(np.clip(1 - rr, 1e-3, 1) / np.clip(1 - b, 1e-3, 1)) * -1      # colour change: total minus dwarf alone
    c2 = ((p - x.pull) / (x.pull / x.significance + .01 * x.pull)) ** 2 + ((de - (x.blue if np.isfinite(x.blue) else x.myblue)) / .045) ** 2; c2 = np.where(ok & (mg / (mg + x.M) > l), c2, 1e9); pr = np.exp(-.5 * (c2 - c2.min())) * 10 ** lg; pr /= pr.sum(); pm = pr.sum(1); cum = np.cumsum(pm); R.append((x.source_id, x.m2, x.blue, x.myblue, c2.min(), np.interp(.5, cum, mg[:, 0]), pm[mg[:, 0] < .47].sum(), pm[(mg[:, 0] >= .52) & (mg[:, 0] < .75)].sum(), 10 ** (np.interp(.5, np.cumsum(pr.sum(0)), lg[0]) - 9), x.P))
R = pd.DataFrame(R, columns="source_id dark blue myblue chi2 true p_light p_ord age P".split()); R.to_csv(O + "true.csv", index=False)
for lab, z in (("all", R), ("not blue", R[R.blue.fillna(R.myblue) > -.1]), ("blue", R[R.blue.fillna(R.myblue) <= -.1])): z = z[z.chi2 < 9]; print(lab, len(z), "expected light (true mass < 0.47)", z.p_light.sum().round(1), "ordinary 0.52 to 0.75", z.p_ord.sum().round(1), "share", (z.p_light.sum() / (z.p_light.sum() + z.p_ord.sum())).round(3))
z = R[(R.blue <= -.1) & (R.dark < .47)]; print(z.sort_values("true").round(3).to_string(index=False))
