"""Round 5 goal 2: finer splits of the corrected zero point, dark dwarfs as a check."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zp as Q, zpnui as N
d = Q.load(); d["r"] = Q.real(d, False); g = d[(d.kind == "G") & (d.nueff < 1.5)].reset_index(drop=True)
def one(t, x, s1=False):
    if s1: y = x.r + np.log(x.parallax / (x.parallax - x.zp)) + .9 * x.dim; w = 1 / (x.rel ** 2 + .012 ** 2); z = -y * (x.parallax - x.zp); wz = w / (x.parallax - x.zp) ** 2; k = np.abs(y * np.sqrt(w)) < 3; m = (wz * z)[k].sum() / wz[k].sum(); print(f"  {t:26s} n {k.sum():6d} corrected Z with s = 1: {1000*m:+.1f} +- {1000/wz[k].sum()**.5:.1f}"); return
    c = N.solve(x, [], True)[0]; e = N.err(x, [], True, 25); print(f"  {t:26s} n {len(x):6d} corrected Z {1000*c[1]:+.1f} +- {1000*e[1]:.1f}")
for c, b in (("g", [4, 7, 8, 9, 10, 11, 12, 13, 14]), ("nueff", [1.2, 1.34, 1.38, 1.42, 1.46, 1.48, 1.5]), ("yr", [0, .3, .5, .8, 1.2, 1.6, 2, 2.5, 3, 4, 5]), ("ecl_lat", [-90, -60, -30, 0, 30, 60, 90]), ("astrometric_n_good_obs_al", [0, 400, 600, 800, 3000]), ("MG", [-5, -1, 0, 1, 2, 2.6])):
    print(c)
    for a, z in zip(b[:-1], b[1:]):
        x = g[g[c].between(a, z)].reset_index(drop=True)
        if len(x) > 100: one(f"{a} to {z}", x, True)
D = d[(d.kind == "D")].copy(); D["Am"] = D.A / D.m1 ** (1 / 3)
for lo in (.66, .7, .75): x = D[D.Am > lo].copy(); y = x.r + np.log(x.parallax / (x.parallax - x.zp)); w = 1 / (x.rel ** 2 + .01 ** 2); k = np.abs(y - y.median()) * np.sqrt(w) < 4; print(f"dark dwarfs A > {lo}: n {k.sum()} of {len(x)}, median parallax {x.parallax.median():.2f}; raw Z with s = 1: {1000*np.average((-x.r*x.parallax)[k], weights=(w/x.parallax**2)[k]):+.1f} +- {1000/(w/x.parallax**2)[k].sum()**.5:.1f}")
