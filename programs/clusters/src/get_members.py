"""Catalogue rows for every globular cluster: gaia_source (G<20) in a proper-motion box, and every NSS row in the cone."""
import sys, os, numpy as np, time
sys.path.insert(0, "."); sys.path.insert(0, "programs/clusters/src")
from gdr4.tap import tap_async
import gctab as gt
c = gt.load(); c["ang"] = np.minimum(np.degrees(5 * c.rhl / c.D / 1e3), 0.7).clip(lower=0.03)
k, n = int(sys.argv[1]), int(sys.argv[2])
cols = """source_id, ra, dec, ra_error, dec_error, parallax, parallax_error, tentative_parallax_bias, pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr,
 ruwe, astrometric_excess_noise, astrometric_gof_al, astrometric_matched_transits, astrometry_origin, winning_source_id_astro, blended, unreliable_astrometry,
 ipd_frac_multi_peak, ipd_frac_odd_win, ipd_gof_harmonic_amplitude, phot_g_mean_mag, bp_rp, phot_bp_n_obs, phot_g_n_obs, radial_velocity, radial_velocity_error,
 rv_nb_transits, radial_velocity_origin, phot_variable_flag, phot_variable_best_class, visibility_periods_used"""
for i in range(k, len(c), n):
    r = c.iloc[i]; f = f"data/clusters/members/{r['name']}.parquet"
    if os.path.exists(f): continue
    try:
        d = tap_async(f"""select {cols} from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({r.ra},{r.dec},{r.ang:.4f}))
          and phot_g_mean_mag<20 and abs(pmra-({r.pmra}))<2.5 and abs(pmdec-({r.pmdec}))<2.5""", verbose=False)
        d.to_parquet(f); print(i, r["name"], len(d), flush=True)
    except Exception as e: print(i, r["name"], "ERR", str(e)[:200], flush=True)
