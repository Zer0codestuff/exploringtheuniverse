"""Companion search around Gl 710 in DR4 (near) and the empirical neighbour-detection limit next to G = 8.6 to 9.6 stars (contrast K)."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap_async
if sys.argv[1] == "near":
    C = "source_id, distance(point(274.96184,-1.938612),point(ra,dec))*3600 as sep, phot_g_mean_mag as g, bp_rp, parallax, parallax_error, pmra, pmdec, ruwe, astrometric_params from gaiadr4.gaia_source where"
    d = tap_async(f"select {C} 1=contains(point(ra,dec),circle(274.96184,-1.938612,0.1))", poll=3); d.to_parquet("data/dynamics/gl710_near.parquet"); w = tap_async(f"select {C} 1=contains(point(ra,dec),circle(274.96184,-1.938612,3)) and parallax>35", poll=3)
    print(len(d), "sources in 6 arcmin, nearest:"); print(d.sort_values("sep").head(8).to_string()); print("counts by separation", np.histogram(d.sep, [0, .4, 1, 2, 3, 5, 10, 20, 30, 60, 120, 360])[0]); n = d[(d.sep > .4) & d.parallax.isna()]; print("without parallax:", len(n), n.sort_values("sep").head(6)[["sep", "g"]].values.tolist())
    print(len(w), "sources with parallax > 35 mas in 3 deg; consistent with 52.44 mas within 5 sigma and better than 15% precision:"); print(w[((w.parallax - 52.44).abs() < 5 * w.parallax_error + 1) & (w.parallax_error < 8)].sort_values("sep").to_string())
else:
    k = int(sys.argv[2]); s = tap_async(f"select top 1500 source_id, ra, dec, l, b from gaiadr4.gaia_source where source_id>={int((.35+.05*k)*4**12)*2**35*12//12} and phot_g_mean_mag>8.6 and phot_g_mean_mag<9.6 and abs(b)<15 and source_id<{int((.40+.05*k)*4**12)*2**35 + 3*4**12*2**35}", poll=3)
    s = s.sample(min(450, len(s)), random_state=1).reset_index(drop=True); r = np.radians
    for j in range(0, len(s), 50):                          # union of constant cones: uses the sky index, joins are aborted by the server
        z = s.iloc[j:j + 50]; d = tap_async("select source_id, ra, dec, phot_g_mean_mag as g from gaiadr4.gaia_source where " + " or ".join(f"1=contains(point(ra,dec),circle({a:.6f},{b:.6f},0.0042))" for a, b in zip(z.ra, z.dec)), poll=3, maxwait=200)
        u = lambda q: np.c_[np.cos(r(q.dec)) * np.cos(r(q.ra)), np.cos(r(q.dec)) * np.sin(r(q.ra)), np.sin(r(q.dec))]; D = np.degrees(np.linalg.norm(u(d)[:, None] - u(z)[None], axis=2)) * 3600; m = D.argmin(1); d["sid"], d["sep"] = z.source_id.values[m], D.min(1); d[d.source_id != d.sid].to_parquet(f"data/dynamics/contrast_{k:02d}_{j:04d}.parquet"); print(k, j, len(s), len(d), flush=True)
