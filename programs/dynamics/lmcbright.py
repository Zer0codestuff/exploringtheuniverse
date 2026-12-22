"""Vetting of Gaia DR4 4766461452770873856: parallax zero point from LMC stars of the same brightness and colour, raw epochs, neighbours."""
import sys, numpy as np, pandas as pd; sys.path[:0] = [".", "programs/dynamics"]
from gdr4.tap import tap, tap_async; from gdr4 import epochs, fit
S = 4766461452770873856
import healpy as hp; Z = []
for k in hp.query_disc(64, hp.ang2vec(81.5, -68.3, lonlat=True), np.radians(1.6), nest=True):
    w = 2**35 * 4**6
    try: Z.append(tap(f"select source_id, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak from gaiadr4.gaia_source where source_id >= {k*w} and source_id < {(k+1)*w} and phot_g_mean_mag > 12 and phot_g_mean_mag < 13.6"))
    except Exception as e: print(k, repr(e)[:60])
z = pd.concat(Z); z = z[(z.bp_rp < .2) & (z.parallax < .15) & z.pmra.between(1.4, 2.4) & z.pmdec.between(-.6, 1.1) & (z.ruwe < 1.2) & (z.ipd_frac_multi_peak < 2)]
p = z.parallax; print("LMC blue stars G 12.3 to 13.4:", len(z), "median parallax %.4f, robust scatter %.4f, median error %.4f" % (p.median(), 1.4826 * (p - p.median()).abs().median(), z.parallax_error.median()))
n = tap("select source_id, ra, dec, phot_g_mean_mag, bp_rp from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle(82.0969228,-56.3299688,0.0083))"); n["sep"] = 3600 * np.hypot((n.ra - 82.0969228) * np.cos(np.radians(-56.33)), n.dec + 56.3299688); print(n.sort_values("sep").round(3).to_string())
for pr in ("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"):
    try: epochs.fetch([S], pr); print(pr, "ok")
    except Exception as e: print(pr, repr(e)[:100])
b = epochs.load(S); print("transits", len(b)); f = {k: fit.linear(b, k) for k in (1, 2, 3)}
for k in f: print({1: "5p", 2: "7p", 3: "9p"}[k], "lnL %.1f" % f[k]["lnL"], {a: (round(float(v), 4), round(float(f[k]["err"][a]), 4)) for a, v in f[k]["p"].items()})
