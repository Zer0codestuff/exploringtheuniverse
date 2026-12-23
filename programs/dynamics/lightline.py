"""Order 3: which dark companions of 0.8 to 2.5 Msun could be ordinary white dwarfs with an overestimated pull? Distance in sigma from the pull of a 0.62 and of a 0.80 Msun white dwarf beside the same host (errors: a0, parallax, period of GAMS, plus the host mass), and the eccentricities of those 3 sigma above"""
import sys; sys.path[:0] = ["programs/dynamics", "."]
import numpy as np, pandas as pd, lightecc as L
from scipy.stats import norm
def run():
    d = L.load("gams").merge(pd.read_parquet(L.O + "gams_q.parquet"), on="source_id"); d["ok"] = (d.qA > .8) & (d.qB > .8); sA = d.gamma * d.sigma_amrf / d.amrf; sM = np.maximum((d.m1_upper - d.m1_lower) / 2, .05 * d.m1)
    for w in (.62, .8): a = lambda M: w / (w + M)**(2 / 3); d["z%02d" % (100 * w)] = (d.gamma - a(d.m1)) / np.hypot(sA, (a(d.m1 - sM) - a(d.m1 + sM)) / 2)
    return d
if __name__ == "__main__":
    d = run(); g = np.random.default_rng(0)
    for lo, hi in ((.55, .75), (.8, .95), (.95, 1.2), (1.2, 2.5)):
        x = d[d.ok & d.m2.between(lo, hi)]; print(f"{lo}-{hi}: {len(x)}; z62 median {x.z62.median():.1f} min {x.z62.min():.1f}; z80 median {x.z80.median():.1f}; above 0.8 by 3 sigma {(x.z80 > 3).sum()}, mean e {x.e[x.z80 > 3].mean():.2f} median {x.e[x.z80 > 3].median():.2f}; rest e {x.e[x.z80 <= 3].mean():.2f}")
    # expected number of ordinary white dwarfs that noise lifts above 0.95 Msun: every dark one of 0.5 to 0.8 with its own Gaussian error of the pull
    o = d[d.ok & d.m2.between(.45, .8)]; a = .95 / (.95 + o.m1)**(2 / 3); s = o.gamma * np.hypot(o.sigma_amrf / o.amrf, .02); print("ordinary ones", len(o), "expected above 0.95 by Gaussian noise: %.3f; with errors 2 times larger %.2f, 3 times %.1f" % tuple(norm.sf((a - o.gamma) / (k * s)).sum() for k in (1, 2, 3)))
    x = d[d.ok & (d.m2.between(.55, .75) | (d.m2.between(.95, 1.2) & (d.z80 > 3)))].reset_index(drop=True); h = (x.m2 > .9).values; s = pd.qcut(x.P, 4, labels=False).values * 10 + pd.qcut(x.M1, 4, labels=False).values; print("3 sigma sample: %d heavy, mean e %.3f vs %.3f, matched p %.5f" % (h.sum(), x.e[h].mean(), x.e[~h].mean(), L.perm(x.e.values, h, s)))
    y = d[d.ok & d.m2.between(.95, 1.2)]; print("0.95-1.2 by e: ", y.groupby(pd.cut(y.e, [0, .15, .3, .5, .7, 1]))[["z62", "z80", "significance"]].agg(["size", "median"]).round(1).to_string())
