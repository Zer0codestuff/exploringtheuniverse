"""Round 9b control with stars: spread of motions in remote clusters with small known velocity spread, same quality cuts and error factors as GD-1. Known values: Baumgardt+ catalogue (distance kpc, line-of-sight spread at the centre km/s)."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "."); from gdr4 import tap; from scipy.optimize import minimize
C = {"NGC 5053": (199.1129, 17.7003, 17.54, 1.7, .18), "NGC 5466": (211.3637, 28.5344, 16.12, 1.6, .18), "Pal 5": (229.0192, -.1210, 21.94, .6, .12), "NGC 4147": (182.5263, 18.5426, 18.54, 1.8, .1), "NGC 7492": (347.1112, -15.6115, 24.39, 1.2, .1), "NGC 288": (13.1885, -26.5826, 8.99, 3.3, .3), "NGC 6101": (246.4505, -72.2022, 14.45, 3.0, .2)}
tot = []
for n, (ra, de, D, s0, r) in C.items():
    d = tap.tap_async("select source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,parallax,parallax_error,phot_g_mean_mag as g,bp_rp,ruwe,ipd_frac_multi_peak from gaiadr4.gaia_source where phot_g_mean_mag between 14 and 19.6 and pmra is not null and 1=contains(point(ra,dec),circle(%f,%f,%f))" % (ra, de, r)); d["ruwe"] = d.ruwe.fillna(9.); R = np.hypot((d.ra - ra) * np.cos(np.radians(de)), d.dec - de) * 60; d["R"] = R
    d = d[(d.ruwe < 1.4) & (d.ipd_frac_multi_peak < 10) & (d.R > .8) & ((d.parallax + .03).abs() < 4 * d.parallax_error)]; d["e"] = np.sqrt(d.pmra_error * d.pmdec_error)
    c = np.array([d.pmra[d.R < 3].median(), d.pmdec[d.R < 3].median()])
    for _ in range(6): w = np.hypot(d.pmra - c[0], d.pmdec - c[1]) < .25; c = np.array([np.average(d[k][w], weights=1 / d.e[w]**2) for k in ("pmra", "pmdec")])
    o = d[np.hypot(d.pmra - c[0], d.pmdec - c[1]) < 1.5]
    def f(p, fac, ret=False):
        s = np.exp(p[0]); w = 1 / (1 + np.exp(-p[1])); a = 0
        for k in ("pmra", "pmdec"): v = s * s + (fac * o[k + "_error"].values)**2; a = a - .5 * (o[k].values - p[2 + (k == "pmdec")])**2 / v - .5 * np.log(2 * np.pi * v)
        return -np.logaddexp(np.log(w) + a, np.log(1 - w) - np.log(np.pi * 1.5**2)).sum()
    out = []
    for fac in (1., 1.08, 1.12):
        z = minimize(f, [np.log(.02), 1., *c], args=(fac,), method="Nelder-Mead", options=dict(maxiter=3000)); g = np.linspace(-7, -1.5, 111); L = np.array([-f([x, *z.x[1:]], fac) for x in g]); P = np.exp(L - L.max()) * np.exp(g); P /= P.sum(); cu = np.cumsum(P); out.append(4.7405 * D * np.exp(np.interp([.16, .5, .84], cu, g)))
    w = 1 / (1 + np.exp(-z.x[1])); print("%-9s members %4.0f median error %.2f km/s | known %.1f (centre) | measured with factor 1.00: %.2f, 1.08: %.2f (%.2f to %.2f), 1.12: %.2f" % (n, w * len(o), o.e.median() * 4.74 * D, s0, out[0][1], out[1][1], out[1][0], out[1][2], out[2][1]), flush=True)
    hw = z.x; q = np.hypot(o.pmra - hw[2], o.pmdec - hw[3]) < 4 * np.hypot(o.e * 1.08, .02); q = o[q]; tot.append(pd.DataFrame(dict(n=n, g=q.g, z1=(q.pmra - hw[2]) / np.hypot(q.pmra_error, .7 * s0 / 4.74 / D), z2=(q.pmdec - hw[3]) / np.hypot(q.pmdec_error, .7 * s0 / 4.74 / D))))
t = pd.concat(tot); t = t[t.n.isin(["NGC 5053", "NGC 5466", "Pal 5", "NGC 4147", "NGC 7492"])]; mad = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
for a, b in ((15, 17), (17, 18), (18, 18.7), (18.7, 19.2), (19.2, 19.6)): k = t.g.between(a, b); z = np.r_[t.z1[k], t.z2[k]]; print("stars G %.1f to %.1f: error factor if the known spread (0.7 of the centre) is right: %.3f +- %.3f" % (a, b, mad(z), mad(z) * 1.17 / np.sqrt(len(z))))
