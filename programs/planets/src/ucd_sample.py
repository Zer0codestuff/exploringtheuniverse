"""Volume-limited ultracool sample: DR4 sources within 40 pc, M_G > 13.4 and G - RP > 1.35 (M6.5 and later), G < 20.8. -> out/ucd_cat.parquet"""
import sys; sys.path.insert(0, '.'); from gdr4 import tap; import pandas as pd, numpy as np
O = 'programs/planets/out/'; c = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,radial_velocity,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,ipd_frac_odd_win,astrometric_excess_noise,astrometric_matched_transits,visibility_periods_used,phot_bp_rp_excess_factor,duplicated_source,nu_eff_used_in_astrometry,pseudocolour,non_single_star"
have = set(tap.tap("select top 1 * from gaiadr4.gaia_source").columns); c = ','.join(x for x in c.split(',') if x in have); print('columns', c); R = []
from multiprocessing.pool import ThreadPool
def get(z):
    a, b = z
    q = f"select {c} from gaiadr4.gaia_source where parallax>{a} and parallax<={b} and parallax_error<1.4 and phot_g_mean_mag between 13 and 20.9 and phot_g_mean_mag-phot_rp_mean_mag>1.3"
    for k in range(4):
        try: d = tap.tap_async(q); break
        except Exception as e: err = str(e)[:80]
    else: print('FAILED', z, err, flush=True); return None
    print(a, b, len(d), 'TRUNCATED' if len(d) >= 50000 else '', flush=True); return d
bins = [(x, x + .5) for x in np.arange(25, 32, .5)] + [(x, x + 1) for x in np.arange(32, 40)] + [(40, 43), (43, 47), (47, 53), (53, 60), (60, 75), (75, 100), (100, 1000)]
R = [x for x in ThreadPool(4).map(get, bins, chunksize=1) if x is not None]
d = pd.concat(R, ignore_index=True); d['MG'] = d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10; d = d[(d.MG > 13.2) & (d.parallax / d.parallax_error > 15)].reset_index(drop=True); d['grp'] = d.phot_g_mean_mag - d.phot_rp_mean_mag; d.to_parquet(O + 'ucd_cat.parquet'); print(len(d)); print(d[['MG', 'grp', 'bp_rp', 'phot_g_mean_mag', 'parallax', 'parallax_error', 'ruwe']].describe(percentiles=[.05, .25, .5, .75, .95]).round(2)); print('ruwe null', d.ruwe.isna().mean())
