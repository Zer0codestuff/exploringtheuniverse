"""AUDIT: does the peak of ordinary white dwarfs fix the zero point of the red dwarf masses? Own recount with the hosts scaled; own blue cut from companions.csv, else own estimate."""
import contextlib, io, warnings, numpy as np, pandas as pd; warnings.simplefilter("ignore")
s = open("programs/lensing/audcut.py").read().split("if __name__")[0]; exec(s)
b = pd.read_csv("nodes/stars-cut-short-missing-at-1-au/quiet_red_dwarfs.csv.gz"); from scipy.spatial import cKDTree
f = lambda RP, K, J, H, plx: np.c_[(RP - K) / .10, (K + 5 * np.log10(plx) - 10) / .25, (J - K) / .05, (H - K) / .05]; T = cKDTree(f(b.RP, b.K, b.J, b.H, b.parallax)); col = (b.BP - b.RP).values; edge = lambda M: np.maximum(.30, np.interp(M, [.44, .48], [.283, .334]))
for k in (.85, .9, .95, 1., 1.05, 1.1):
    with contextlib.redirect_stdout(io.StringIO()): d = count(k)
    d = d[d.S38 > 20].copy(); d["blue"] = d.bp - d.rp - np.median(col[T.query(f(d.rp, d.k, d.j_m, d.h_m, d.parallax), 60)[1]], 1); x = d[d.blue > -.1]; L = ((x.m2 > edge(x.M)) & (x.m2 < .47)); W = x.m2.between(.52, .75); p = x.m2[x.m2.between(.50, .72)]; h, e = np.histogram(x.m2, np.arange(.4, .85, .02)); c = e[h.argmax()] + .01
    core = x.m2[(x.m2 - c).abs() < .06]; print(f"hosts x {k}: light {L.sum()}, ordinary {W.sum()}, raw share {L.sum()/(L.sum()+W.sum()):.3f}; ordinary peak: median within 0.06 of the mode {core.median():.3f} +- {core.std()/len(core)**.5*1.25:.3f} (n {len(core)}); periods 0.9 to 1.1 yr: light {(L&x.P.between(.9,1.1)).sum()} ordinary {(W&x.P.between(.9,1.1)).sum()}")
