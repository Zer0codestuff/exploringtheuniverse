"""Zero point outside the clusters: quasars within 6 deg of M2 and M15, by magnitude; and the published bias column of the claimed stars."""
import sys; sys.path[:0] = ["."]; import numpy as np; from gdr4 import tap as T
for n, ra, de in (("M2", 323.36, -.82), ("M15", 322.49, 12.17)):
    q = T.tap(f"SELECT g.parallax,g.parallax_error,g.phot_g_mean_mag FROM gaiadr4.agn_cross_id a JOIN gaiadr4.gaia_source g ON g.source_id=a.source_id WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{de},6)) AND g.phot_g_mean_mag<19.5"); w = 1 / q.parallax_error**2; print(n, len(q), (q.parallax * w).sum() / w.sum(), 1 / w.sum()**.5)
