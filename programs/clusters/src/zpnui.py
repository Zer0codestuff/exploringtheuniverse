"""Round 5 goal 2: giants, linear fit with nuisance terms. zpnui.py blind | open | sim. r = ln s - Z/plx - c dim + terms; clipped at 3 sigma around the model, iterated."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zp as Q
def solve(d, terms, corr=False, clip=3., n=25, tau=.012):
    pl = d.parallax - (d.zp if corr else 0.); y = d.r.values + (np.log(d.parallax) - np.log(pl)).values; X = np.c_[np.ones(len(d)), -1 / pl, -d.dim, *[t(d) for t in terms]]; w = 1 / np.sqrt(d.rel.values ** 2 + tau ** 2); k = np.ones(len(d), bool)
    Zc = 0.; pl = pl.values
    for _ in range(n):                                                      # exact ln(1 - Z/plx), expanded around the last Z
        q = np.clip(1 - Zc / pl, .3, None); X[:, 1] = -1 / (pl * q); y1 = y - np.log(q) - Zc / (pl * q); c, *_ = np.linalg.lstsq(X[k] * w[k, None], y1[k] * w[k], rcond=None); u = (y1 - X @ c) * w; k2 = np.abs(u) < clip
        if (k2 == k).all() and abs(c[1] - Zc) < 1e-6: break
        k, Zc = k2, c[1]
    return c, k
def err(d, terms, corr, n=40): g = np.random.default_rng(3); return np.std([solve(d.iloc[g.integers(0, len(d), len(d))], terms, corr)[0] for _ in range(n)], axis=0)
T = {"none": [], "noise of a0, noise of K": [lambda d: d.ra ** 2, lambda d: d.rK ** 2], "ln period": [lambda d: np.log(d.yr / 2)], "G": [lambda d: d.g - 11], "MG": [lambda d: d.MG - 1], "colour": [lambda d: (d.nueff - 1.43) * 10], "A": [lambda d: d.A - .35], "1/a0": [lambda d: 1 / d.semi_major_axis], "all of them": [lambda d: d.ra ** 2, lambda d: d.rK ** 2, lambda d: np.log(d.yr / 2), lambda d: d.g - 11, lambda d: (d.nueff - 1.43) * 10, lambda d: d.A - .35]}
if __name__ == "__main__":
    m = sys.argv[1]; d = Q.load(); g = d[(d.kind == "G") & (d.nueff < 1.5)].reset_index(drop=True)
    if m == "sim60":
        for z0 in (-.06, 0.):
            for nm, k in (("all", g.g > 0), ("parallax < 1", g.parallax < 1), ("parallax > 1", g.parallax > 1)):
                v = []
                for s in range(6): x = g[k].reset_index(drop=True); x["r"] = Q.sim(x, 50 + s, Zp=z0); c = solve(x, [])[0]; v.append([1000 * c[1], c[0]])
                print("simulated, true Z %.0f, %s: Z %.1f +- %.1f, ln s %.4f (true .0100)" % (1000 * z0, nm, np.mean(v, 0)[0], np.std(v, 0)[0] / 6 ** .5, np.mean(v, 0)[1]), flush=True)
    elif m == "sim":
        for t in ("none", "noise of a0, noise of K", "ln period"):
            for nm, k in (("all", g.g > 0), ("dim < 0.005", g.dim < .005), ("P < 0.8 yr", g.yr < .8), ("P 3 to 5 yr", g.yr > 3)):
                v = []
                for s in range(6): x = g[k].reset_index(drop=True); x["r"] = Q.sim(x, 50 + s); v.append(1000 * solve(x, T[t])[0][1])
                print(f"simulated, true -30, terms {t:26s} {nm:14s} {np.mean(v):.1f} +- {np.std(v)/6**.5:.1f}", flush=True)
    else:
        g["r"] = Q.real(g, m == "blind")
        for corr in (False, True):
            print("== after the tentative DR4 correction" if corr else "== raw")
            for t in T: c, k = solve(g, T[t], corr); e = err(g, T[t], corr); print(f"  terms {t:26s} Z {1000*c[1]:7.1f} +- {1000*e[1]:.1f} ln s {c[0]:.4f} light {c[2]:.2f} other {np.round(c[3:], 4)} +- {np.round(e[3:], 4)} clipped {1-k.mean():.3f}", flush=True)
            for nm, k in (("dim < 0.005", g.dim < .005), ("dim < 0.005 and a0 error < 2 percent", (g.dim < .005) & (g.ra < .02)), ("a0 > 0.5 mas", g.semi_major_axis > .5), ("P > 3 yr", g.yr > 3), ("P < 0.8 yr", g.yr < .8), ("parallax < 1", g.parallax < 1), ("parallax > 1", g.parallax > 1), ("G < 10", g.g < 10), ("G 10 to 11.5", g.g.between(10, 11.5)), ("G > 11.5", g.g > 11.5), ("nueff < 1.40", g.nueff < 1.4), ("nueff 1.40 to 1.45", g.nueff.between(1.4, 1.45)), ("nueff > 1.45", g.nueff > 1.45), ("ecl lat < -45", g.ecl_lat < -45), ("-45 to 0", g.ecl_lat.between(-45, 0)), ("0 to 45", g.ecl_lat.between(0, 45)), ("> 45", g.ecl_lat > 45)): x = g[k].reset_index(drop=True); c, _ = solve(x, [], corr); e = err(x, [], corr); print(f"  {nm:38s} n {len(x):6d} Z {1000*c[1]:7.1f} +- {1000*e[1]:.1f} (mean tentative bias {1000*np.average(x.zp, weights=1/x.parallax**2):.1f}) ln s {c[0]:.4f} +- {e[0]:.4f}", flush=True)
