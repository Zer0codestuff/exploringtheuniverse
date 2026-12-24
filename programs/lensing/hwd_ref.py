import sys; sys.path.insert(0, "."); from gdr4.tap import tap; from gdr4 import epochs; import pandas as pd
print(tap("select source_id, ra, dec, phot_g_mean_mag as g, phot_bp_mean_mag as bp, phot_rp_mean_mag as rp, ruwe, parallax from gaiadr4.gaia_source where source_id in (312030271703261440, 312030267408341504)").to_string())
Q = ("select source_id, phot_g_mean_mag as g, phot_bp_mean_mag-phot_rp_mean_mag as c, ruwe, astrometric_matched_transits as n, ipd_frac_multi_peak as mp, ipd_gof_harmonic_amplitude as amp from gaiadr4.gaia_source where random_index between {a} and {b} and phot_g_mean_mag between 15.55 and 16.05 and phot_bp_mean_mag-phot_rp_mean_mag between 2.05 and 2.5 and parallax>4 and ruwe between 0.9 and 1.1 and astrometric_matched_transits between 60 and 130")
from concurrent.futures import ThreadPoolExecutor as TP
def one(k):
    for _ in range(4):
        try: return tap(Q.format(a=k * 5000000, b=k * 5000000 + 4999999))
        except Exception as e: print(k, str(e)[:50], flush=True)
with TP(4) as p: d = pd.concat([x for x in p.map(one, range(20)) if x is not None])
print(len(d), d.describe().round(2).to_string()); d = d[(d.mp == 0) & (d.amp < .05)].head(160); d.to_csv("data/lensing/hwd/ref.csv", index=False); x = epochs.fetch(d.source_id.tolist(), "EPOCH_IMAGE"); print(len(d), len(x))
