"""Re-derive the headline numbers. About 3 minutes with 5 processes. Needs numpy, scipy, pandas, pyarrow, numba, requests, datafusion.
1. refit gamma per bin and the amplitude A from pairs.csv.gz with binary templates rebuilt from scratch and the frozen residual-companion templates;
2. re-derive separation, masses, x and psi of 60 random pairs from the public gaiadr4.gaia_source table;
3. re-derive the epoch veto statistics of 12 of these pairs from the raw epoch files on the ESA CDN.
Option --local skips steps 2 and 3."""
import os, sys, numpy as np, pandas as pd
os.environ.setdefault("NUMBA_NUM_THREADS", "1"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H + "/programs/dynamics", H]; os.chdir(H)
import wbfit as F, wbtrip as Tr, wb_mock2 as M

if __name__ == "__main__":
    c = pd.read_csv("pairs.csv.gz"); T = F.binaries(); z = np.load(Tr.D + "wbtt_inj.npz")
    ok = np.all([(c["T7_" + i] <= 10.2) & (c["TO_" + i] <= 27.5) & (c["R_" + i] <= 1.93) for i in "12"], 0) & c.ep; print("pairs passing the veto recomputed from the statistics: %d (table %d)" % (ok.sum(), c.C2.sum()))
    R = {}
    for lev, k, li in (("C1", c.ep, 0), ("C2", ok, 1), ("C3", c.C3, 2)):
        q = c[k & (c.x < 5)]; r = R[lev] = M.fit(q.x.values, q.psi.values, q.sig.values, q.lg.values, T, z["T"][li], z["S"][li]); a = r[0]
        print("%s n=%d gamma (low to high acceleration) %s | A = %.2f [%.2f, %.2f], lnL(A=1) - lnL(A=0) = %.1f, mass scale %.2f" % (lev, len(q), " ".join("%.2f [%.2f, %.2f]" % (x["gamma"], x["lo"], x["hi"]) for x in r), a["A"], a["Alo"], a["Ahi"], a["Adl"], a["AK"]))
    a = R["C2"][0]; s = np.hypot(1.25 * (a["Ahi"] - a["Alo"]) / 2, .13); print("PRIMARY: A = %.2f +/- %.2f (preregistered error). Boost A = 1 excluded at %.1f sigma; Newton at %.1f sigma; A < %.2f at 2 sigma" % (a["A"], s, (1 - a["A"]) / s, a["A"] / s, a["A"] + 2 * s))
    lo = c.lg < -10; print("lowest bin, x > 1.6: passing %.1f%%, flagged %.1f%%; median x %.3f and %.3f" % (100 * (c.x[lo & ok] > 1.6).mean(), 100 * (c.x[lo & c.ep & ~ok] > 1.6).mean(), c.x[lo & ok].median(), c.x[lo & c.ep & ~ok].median()))
    if "--local" in sys.argv: sys.exit()
    import gdr4.tap as tp; tp.CACHE = H + "/cache/tap"; os.makedirs(tp.CACHE, exist_ok=True); import mlr, wb_cat as WC
    t = pd.read_csv("check_pairs.csv").merge(c, on=["source_id1", "source_id2"]); ids = ",".join(str(i) for i in np.r_[t.source_id1, t.source_id2])
    g = tp.tap_async("select source_id,ra,dec,l,b,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag,radial_velocity,radial_velocity_error,tentative_parallax_bias from gaiadr4.gaia_source where source_id in (%s)" % ids, poll=3, verbose=False)
    g["parallax"] -= g.tentative_parallax_bias.fillna(0); g["mass"] = mlr.mass((g.phot_g_mean_mag + 5 * np.log10(g.parallax / 100)).clip(1, 16)); ix = pd.Series(range(len(g)), g.source_id); A, B = ix[t.source_id1].values, ix[t.source_id2].values
    w = 1 / g.parallax_error.values ** 2; plx = (g.parallax.values[A] * w[A] + g.parallax.values[B] * w[B]) / (w[A] + w[B]); u = WC.P.unit(g.ra.values, g.dec.values); sep = np.degrees(2 * np.arcsin(np.linalg.norm(u[A] - u[B], axis=1) / 2)) * 3.6e6 / plx; n = WC.build(g, A, B, sep, plx)
    for k in ("s", "lg", "x", "psi", "sig"): print("archive check, 60 pairs, largest |difference| in %-3s: %.2e" % (k, np.nanmax(np.abs(n[k].values - t[k].values))))
    import cdnraw as C, epveto as V; h = t.head(12); i = np.r_[h.source_id1, h.source_id2]; C.fetch(i, 4); mag = g.set_index("source_id").phot_g_mean_mag; S = [V.one((int(k), float(mag[k]))) for k in i]
    for k in ("T7", "TO", "R"): print("raw epochs, 24 stars, largest |difference| in %-2s: %.2e" % (k, np.max(np.abs(np.array([x[k] for x in S]) - np.r_[h[k + "_1"], h[k + "_2"]]))))
