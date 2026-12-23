"""Round 7, T1 with the DR4 column tentative_parallax_bias on star and members (second look, same rule)."""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]; import bulkrows as B, dcnss
D = "data/clusters/r7/"; g = pd.read_parquet(D + "claims_gs.parquet").set_index("source_id")
for n, ra, de, p0, dist in (("M2", 323.36258, -.82325, (3.473, -2.166), 11.69), ("M15", 322.49304, 12.167, (-.628, -3.809), 10.71)):
    d = pd.read_parquet(D + n + "_in.parquet"); R = np.hypot((d.ra - ra) * np.cos(np.radians(de)), d.dec - de) * 60; s = np.hypot(.15, np.hypot(d.pmra_error, d.pmdec_error)); k = d[(d.ruwe < 1.2) & (R > 1.5) & (R < 12) & (np.hypot(d.pmra - p0[0], d.pmdec - p0[1]) < 2.5 * s) & (d.parallax.abs() < .5) & (d.phot_g_mean_mag < 17)]
    p = D + n + "_bias.parquet"
    if not os.path.exists(p): B.rows(B.GS, list(k.source_id) + (list(g.index) if n == "M2" else []), ["source_id", "tentative_parallax_bias"], 3).to_parquet(p)
    b = pd.read_parquet(p).set_index("source_id").tentative_parallax_bias; k = k.assign(p=k.parallax - k.source_id.map(b)); k = k[k.p.notna()]
    for lo, hi in ((11, 13.5), (13.5, 15), (15, 16), (16, 17)):
        x = k[k.phot_g_mean_mag.between(lo, hi)]; z = (x.p - np.median(x.p)) / x.parallax_error; print(n, lo, hi, len(x), "corrected median %.4f +- %.4f" % (np.median(x.p), 1.25 * x.p.std() / len(x)**.5), "1/D %.4f" % (1 / dist), "factor %.2f" % (1.4826 * np.median(abs(z))))
    if n == "M2": K, BB = k, b
z = (K.p - np.median(K.p)) / K.parallax_error; x = K.phot_g_mean_mag < 15; f = 1.4826 * np.median(abs(z[x])); m = np.median(K.p[x]); em = 1.25 * K.p[x].std() / x.sum()**.5; print("pooled G<15: n", x.sum(), "factor %.2f mean %.4f +- %.4f" % (f, m, em), "share beyond 3 (scaled)", (abs(z[x]) > 3 * f).mean())
for i, (n, dc) in {6911870360985029632: ("A", 11.21), 2685523104637923968: ("B", 10.76), 2686021935024183552: ("2P", 11.47)}.items():
    p = g.parallax[i] - BB[i]; e = np.hypot(f * g.parallax_error[i], em); need = m + 1 / dc - 1 / 11.69; print(n, "bias %.4f corrected %.4f +- %.4f needed %.4f pull %.2f" % (BB[i], p, e, need, (p - need) / e), "1/p = %.1f kpc" % (1 / p))
i = 898707303799931392; print("J0731 bias %.4f corrected %.4f +- %.4f: %.3f kpc" % (BB[i], g.parallax[i] - BB[i], g.parallax_error[i], 1 / (g.parallax[i] - BB[i])))
