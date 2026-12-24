"""How often does DR4 list a close pair as two sources? Counts of chance pairs in dense fields against separation: without blending they grow as the separation. Pairs as our injected ones: brighter star G 18 to 20.3, combined G < 20.3, share of the fainter 0.2 to 0.5."""
import sys; sys.path.insert(0, "."); import numpy as np, pandas as pd; from gdr4 import tap
O = []
from scipy.spatial import cKDTree
for ra, de in ((272.5, -31.0), (268.0, -34.5), (275.0, -27.5), (262.0, -38.0), (270.9, -29.5), (283.0, -23.0)):
    try: d = tap.tap_async(f"select source_id,ra,dec,phot_g_mean_mag as g from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({ra},{de},0.3)) and phot_g_mean_mag between 18 and 21.6")
    except Exception as e: print(ra, de, repr(e)[:200], flush=True); continue
    X = np.c_[(d.ra - ra) * np.cos(np.radians(d.dec)), d.dec - de] * 3600; t = cKDTree(X).query_pairs(1.6, output_type="ndarray"); g = d.g.values; g1, g2 = np.minimum(g[t[:, 0]], g[t[:, 1]]), np.maximum(g[t[:, 0]], g[t[:, 1]]); print(ra, de, "stars", len(d), "pairs", len(t), flush=True); O.append(pd.DataFrame(dict(g1=g1, g2=g2, sep=np.hypot(*(X[t[:, 0]] - X[t[:, 1]]).T), field=ra)))
o = pd.concat(O); o.to_csv("data/lensing/qso/splitrate.csv", index=False)
f = 1 / (1 + 10 ** (.4 * (o.g2 - o.g1))); G = o.g1 - 2.5 * np.log10(1 + 10 ** (-.4 * (o.g2 - o.g1))); k = (f > .2) & (G < 20.3); b = np.array([.1, .2, .25, .3, .35, .4, .45, .5, .6, .7, .8, .9, 1, 1.2, 1.4, 1.6]); h = np.histogram(o.sep[k], b)[0]; A = np.pi * (b[1:] ** 2 - b[:-1] ** 2); w = (b[:-1] >= 1.); n0 = h[w].sum() / A[w].sum()
for i in range(len(h)): print("%.2f to %.2f arcsec: %6d pairs, expected %8.1f, listed as two %.3f" % (b[i], b[i + 1], h[i], n0 * A[i], h[i] / (n0 * A[i])))
