"""Eccentricity of dark companions against mass: 100 pc sample (dcfinal.py) and the held-out DPAC sample at 100 to 250 pc. Rules frozen in LOG.md 2026-12-22 14:00."""
import sys, os, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B, dcfinal as F, mlr
D = "data/dynamics/vol/"; H = D + "held.parquet"; g = np.random.default_rng(1)
def perm(e, M, wl, wh, N=100000):
    """weighted mean e of the heavy minus the light bin; wl, wh = weights of every star if it were light or heavy"""
    h = M; s = lambda h: (e * wh * h).sum() / (wh * h).sum() - (e * wl * ~h).sum() / (wl * ~h).sum(); o = s(h); n = 0
    for _ in range(N): n += s(g.permutation(h)) >= o
    return o, (n + 1) / (N + 1)
def show(d, name, wl, wh):
    h = (d.m2 >= .95).values; e = d.e.values; print(f"{name}: light {(~h).sum()}, heavy {h.sum()}; weighted mean e {np.average(e[~h], weights=wl[~h]):.3f} and {np.average(e[h], weights=wh[h]):.3f}; median {np.median(e[~h]):.2f} and {np.median(e[h]):.2f}; e < 0.3: {(e[~h] < .3).mean():.2f} and {(e[h] < .3).mean():.2f}"); o, p = perm(e, h, wl, wh); print("   difference %.3f, permutation p = %.2g" % (o, p)); return o, p
if __name__ == "__main__":
    d = pd.read_parquet(D + "final.parquet"); E = F.Eff(F.mocks()); q = d[d.dark & d.P.between(3, 30) & (d.m2.between(.45, .8) | d.m2.between(.95, 2.))]; print(q[q.m2 > .95][["source_id", "P", "e", "m2"]].to_string()); show(q, "100 pc", 1 / E(q.P, q.e, np.full(len(q), .6)), 1 / E(q.P, q.e, np.full(len(q), 1.25)))
    if not os.path.exists(H):
        c = "source_id ra dec solution_type period period_error eccentricity eccentricity_error parallax parallax_error significance gof flags a_thiele_innes b_thiele_innes f_thiele_innes g_thiele_innes".split(); a = B.scan("Non-single_stars/NssTwoBodyOrbit/", "parallax > 4 and parallax < 10 and period > 700 and period < 2200", c, 2); m = pd.read_parquet("data/dynamics/nssbulk/NssMasses.parquet"); a = a.merge(m, on="source_id", how="inner"); a.to_parquet(H)
    a = pd.read_parquet(H); print(len(a), "DPAC orbits, 4 to 10 mas, 700 to 2200 d"); print(a.combination_method.value_counts().head()); print(a[["m1", "m2", "fluxratio", "fluxratio_upper", "significance", "eccentricity_error"]].describe().round(3).to_string())
