"""Goal E: DR4 orbits (P > 1300 d) of stars at 200 to 350 pc with their parent photometry. Output data/dynamics/hw/nss.parquet"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap_async
D = "data/dynamics/hw/"; os.makedirs(D, exist_ok=True); o = []
for t in ("nss_two_body_orbit", "nss_multiple_orbits"):
    q = tap_async(f"select o.source_id, o.solution_type, o.period, o.eccentricity, o.parallax as plx_nss, o.a_thiele_innes, o.b_thiele_innes, o.f_thiele_innes, o.g_thiele_innes, o.significance, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, g.ruwe from gaiadr4.{t} as o join gaiadr4.gaia_source as g on g.source_id = o.source_id where o.parallax between 2.7 and 5.2 and o.period > 1300 and g.phot_g_mean_mag < 16.5", poll=5, verbose=False, maxwait=3000); q["tab"] = t; o.append(q); print(t, len(q), flush=True)
o = pd.concat(o); a, b, f, g = (o[c + "_thiele_innes"].astype(float) for c in "abfg"); u, w = (a**2 + b**2 + f**2 + g**2) / 2, a * g - b * f; o["a0"] = np.sqrt(u + np.sqrt(np.maximum(u**2 - w**2, 0))); o["yr"] = o.period / 365.25; o["Ad"] = o.a0 / o.plx_nss / o.yr**(2 / 3); o["MG"] = o.phot_g_mean_mag + 5 * np.log10(o.plx_nss / 100); o.to_parquet(D + "nss.parquet")
k = o[o.MG.between(3, 8.2) & (o.yr > 4)]; print("FGK, P > 4 yr:", k.source_id.nunique(), {(lo, x): int(k[(k.plx_nss.between(*((2.857, 5.)))) & (k.Ad > x) & (k.Ad < 1.1)].source_id.nunique()) for lo in (0,) for x in (.3, .35, .4, .45, .5, .55, .6)})
