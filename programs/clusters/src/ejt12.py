"""Round 7, T1 and T2: DR4 parallaxes of the claimed M2 escapees against M2 members, and orbits of all four claimed stars."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
D = "data/clusters/r7/"; g = pd.read_parquet(D + "claims_gs.parquet").set_index("source_id"); rv = pd.read_parquet(D + "claims_rv.parquet").set_index("source_id"); rng = np.random.default_rng(3)
def members(n, ra, de, pm, sig):
    d = pd.read_parquet(D + n + "_in.parquet"); d["R"] = np.hypot((d.ra - ra) * np.cos(np.radians(de)), d.dec - de) * 60; d = d[(d.ruwe < 1.2) & (d.R > 1.5) & (d.R < 12) & d.parallax.notna()]
    for _ in range(5):
        u, v = d.pmra - pm[0], d.pmdec - pm[1]; s = np.hypot(sig, np.hypot(d.pmra_error, d.pmdec_error)); k = d[(np.hypot(u, v) < 2.5 * s) & (d.parallax.abs() < .5)]; w = 1 / (k.pmra_error**2 + sig**2); pm = np.array([(k.pmra * w).sum(), (k.pmdec * w).sum()]) / w.sum()
    return k, pm, 1 / np.sqrt(w.sum())
MB = {}
for n, ra, de, p0, D0 in (("M2", 323.36258, -.82325, (3.445, -2.177), 11.69), ("M15", 322.49304, 12.167, (-.648, -3.801), 10.71)):
    k, pm, e = members(n, ra, de, np.array(p0), .15); MB[n] = (k, pm); print(n, "members", len(k), "DR4 pm", pm.round(4), "+-", round(e, 4), "table", p0)
    for lo, hi in ((11, 13), (13, 14), (14, 15), (15, 16), (16, 17), (17, 18)):
        x = k[k.phot_g_mean_mag.between(lo, hi)]
        if len(x) < 5: continue
        w = 1 / x.parallax_error**2; m = np.median(x.parallax); m = (x.parallax * w).sum() / w.sum() if len(x) < 8 else m; z = (x.parallax - m) / x.parallax_error; print("  G", lo, hi, "n", len(x), "median plx %.4f" % m, "expected 1/D %.4f" % (1 / D0), "scatter factor", round(1.4826 * np.median(np.abs(z)), 2), "std", round(z.clip(-5, 5).std(), 2))
print("T1")
dc = {6911870360985029632: ("A", 11.210, .09445, .02474), 2685523104637923968: ("B", 10.760, .05159, .01548), 2686021935024183552: ("2P", 11.470, .13610, .01539)}
k = MB["M2"][0]
for i, (n, d, p3, e3) in dc.items():
    s = g.loc[i]; near = k[(k.phot_g_mean_mag - s.phot_g_mean_mag).abs() < .75]; m = np.median(near.parallax); em = 1.25 * near.parallax.std() / np.sqrt(len(near)); f = max(1, 1.4826 * np.median(np.abs(near.parallax - m) / near.parallax_error)); need = 1 / d - 1 / 11.69; got = s.parallax - m; e = np.hypot(f * s.parallax_error, em)
    print(n, "G %.2f" % s.phot_g_mean_mag, "DR3 %.3f+-%.3f DR4 %.4f+-%.4f" % (p3, e3, s.parallax, s.parallax_error), "members", len(near), "mean %.4f" % m, "factor %.2f" % f, "star-M2 %.4f+-%.4f needed %.4f: %.2f sigma" % (got, e, need, (got - need) / e), "distance %.1f (%.1f to %.1f)" % (1 / (got + 1 / 11.69), 1 / (got + e + 1 / 11.69), 1 / (got - e + 1 / 11.69)))
print("T2: free distance, DR4"); N = 20000
T = {"M2": (323.36258, -.82325, 11.69, .11, -3.78, .3, 110.8), "M15": (322.49304, 12.167, 10.71, .1, -106.84, .3, 132.1)}
for i in list(dc) + [898707303799931392]:
    c = "M15" if i == 898707303799931392 else "M2"; n = "J0731" if c == "M15" else dc[i][0]; s = g.loc[i]; t = T[c]; pm = MB[c][1]; z = rng.standard_normal((9, N)); z[:, 0] = 0
    if n == "J0731": dist = [("phot 1.295", 1.2952 + .0131 * z[0]), ("plx DR4", 1 / np.clip(s.parallax + .035 + s.parallax_error * z[0], .3, None))]; v, ev = 196.68, 6.97
    else:
        near = k[(k.phot_g_mean_mag - s.phot_g_mean_mag).abs() < .75]; off = 1 / 11.69 - np.median(near.parallax); v, ev = rv.loc[i, "radial_velocity"], rv.loc[i, "radial_velocity_error"]
        dist = [("plx DR4", 1 / np.clip(s.parallax + off + s.parallax_error * z[0], .02, None)), ("needed", np.full(N, dc[i][1])), ("scan +-3s", 1 / np.clip(s.parallax + off + s.parallax_error * 3 * rng.uniform(-1, 1, N), .02, None))]
    for lab, d in dist:
        for m in O.MOD:
            a = O.cart(s.ra, s.dec, d, s.pmra + s.pmra_error * z[1], s.pmdec + s.pmdec_error * z[2], v + ev * z[3]); b = O.cart(t[0], t[1], t[2] + t[3] * z[4], pm[0] + .02 * z[5], pm[1] + .02 * z[6], t[4] + t[5] * z[7]); Tm = 40 if c == "M15" else 12
            tt, a = O.run(a, -Tm, .05, m); _, b = O.run(b, -Tm, .05, m); q, te, vr = O.closest(a, b, tt); l = q < t[6]
            print(n, lab, m, "nominal %.0f pc %.2f Myr %.0f km/s" % (q[0], te[0], vr[0]), "16/50/84", np.percentile(q, [16, 50, 84]).round(), "in rt %.3f" % l.mean(), "best d %.2f" % d[q.argmin()], "min %.0f" % q.min())
