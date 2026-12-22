"""How good are Tycho-2 1991 positions? Compare them with DR4 back-propagated for well-behaved single stars like HD 7977."""
import os, sys, numpy as np
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
from gdr4.tap import tap_async
T = tap_async("""select id, ra*1000000 as r6, dec*1000000 as d6, ra, dec, ep_ra1990, ep_de1990, e_ra_deg, e_de_deg, vt_mag from public.tycho2
 where 1=contains(point('ICRS',ra,dec),circle('ICRS',20.13,61.88,9)) and vt_mag between 8.6 and 9.6 and ep_ra1990 is not null""", poll=2)
G = tap_async("""select source_id, ra*1000000 as r6, dec*1000000 as d6, ra, dec, pmra, pmdec, parallax, ruwe, phot_g_mean_mag from gaiadr4.gaia_source
 where 1=contains(point('ICRS',ra,dec),circle('ICRS',20.13,61.88,9.1)) and phot_g_mean_mag between 8 and 10 and ruwe < 1.2 and pmra is not null""", poll=2)
from scipy.spatial import cKDTree
u = lambda d: np.c_[np.cos(np.radians(d.dec)) * np.cos(np.radians(d.ra)), np.cos(np.radians(d.dec)) * np.sin(np.radians(d.ra)), np.sin(np.radians(d.dec))]
dd, i = cKDTree(u(G)).query(u(T)); k = dd * 206265 < 3; T, G = T[k].reset_index(drop=True), G.iloc[i[k]].reset_index(drop=True)
print(T[["ep_ra1990", "ep_de1990"]].describe().loc[["min", "50%", "max"]].to_string())
e0 = 1990 if T.ep_ra1990.max() < 10 else 0; cd = np.cos(np.radians(G.dec))
x = (T.r6 - G.r6) * 3.6 * cd - G.pmra * (e0 + T.ep_ra1990 - 2017.5); y = (T.d6 - G.d6) * 3.6 - G.pmdec * (e0 + T.ep_de1990 - 2017.5)
for n, r, e in (("ra", x, T.e_ra_deg), ("dec", y, T.e_de_deg)):
    z = r / e; print(n, len(z), "bias %.2f mas, median formal %.1f, robust pull %.2f, |pull|>3: %.3f, >5: %.4f" % (np.median(r), np.median(e), 1.4826 * np.median(np.abs(z - np.median(z))), np.mean(np.abs(z) > 3), np.mean(np.abs(z) > 5)))
