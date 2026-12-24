"""Round 10: C-19 and S5: artificial streams through the published selections (no real motion used, only errors)."""
import sys, numpy as np, pandas as pd; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import ststream as S, stbias as B; K = S.K; rng = np.random.default_rng(8); G = lambda x, s: np.exp(-.5 * (x / s)**2) / s / 2.5066
t = S.table("C-19"); c = pd.read_parquet(S.O + "c19.parquet").query("kind == 'ms'").sort_values("VRAD_ERR").drop_duplicates("GAIA_SOURCE_ID").set_index("GAIA_SOURCE_ID"); e3 = np.sqrt(c.PMRA_ERROR * c.PMDEC_ERROR).reindex(t.id).values; t["e3"] = e3; e4 = 1.06 * np.sqrt(t.pmra_error * t.pmdec_error).values; ok = np.isfinite(e3); print("C-19 stars", ok.sum(), "DR3 error %.3f DR4 %.3f" % (np.median(e3[ok]), np.median(e4[ok])))
def c19(s, sV, pmin, N=400, d=18.):
    o = []
    for _ in range(N):
        i = rng.choice(np.where(ok)[0], 43); n = 43; E3, E4, eV, eF = e3[i], e4[i], t.eV.values[i], np.hypot(t.efeh.values[i], .1); T = rng.normal(size=(2, n)) * s / K / d; z, w = rng.normal(size=(2, n)), rng.normal(size=(2, n)); m4 = T + z * E4; m3 = T + (.6 * z + .8 * w) * E3; V = rng.normal(size=n) * np.hypot(sV, eV); F = rng.normal(size=n) * np.hypot(.23, eF); q = np.hypot(np.hypot(.09, E3), .03)
        st = .02 * G(m3[0], q) * G(m3[1], q) * G(V, np.hypot(7.8, eV)) * G(F, np.hypot(.23, eF)); bg = .98 * G(m3[0] - 1.2, 2.61) * G(m3[1] - .2, 2.43) * G(V - 34, 128.4) * G(F - 2.57, .83) / .8; k = st / (st + bg) > pmin; y, e = (m4[1] * K * d), E4 * K * d; k &= e < 8; o.append((k.mean() / (e < 8).mean(), B.sig(y[k], e[k]), B.sig(y[e < 8], e[e < 8])))
    return np.nanmean(o, 0), np.std(o, 0)
for pm in (.001, .5, .9):
    for s in (1., 4., 8., 12., 16.): a, q = c19(s, 7.8, pm); print("C-19 published membership > %-5g true across %4.0f: kept %.3f, found %.1f +- %.1f (no selection %.1f)" % (pm, s, a[0], a[1], q[1], a[2]), flush=True)
for n, dk, sv in (("Indus", 15.1, (3, 8, 12)), ("Jhelum", 12., (3, 8, 14)), ("ATLAS", 21.6, (1, 4, 8)), ("Aliqa", 21.6, (1, 4, 8)), ("Phoenix", 17.9, (1, 4, 8))):
    t2 = S.table(n); r = rng.choice(len(t2), min(len(t2), 250), replace=False); e = 1.08 * np.sqrt(t2.pmra_error * t2.pmdec_error).values[r]; e = e[e * K * dk < 6]
    for s in sv: a, q = B.trial(dk, e, 4.5 * e, s, lambda a, b, e: (np.abs(a) < 1) & (np.abs(b) < 1), 40); print("%-7s tightest S5 box (1 mas/yr, DR2 errors) true %4.0f: kept %.3f, found %.2f (no selection %.2f)" % (n, s, a[0], a[1], a[2]), flush=True)
