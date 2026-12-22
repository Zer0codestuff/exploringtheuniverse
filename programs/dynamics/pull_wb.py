"""Stars within 250 pc (parallax > 4 mas, G < 17, |b| > 15) for the wide-binary sample. Usage: pull_wb.py K N"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
from gdr4.tap import tap_async
k, n = int(sys.argv[1]), int(sys.argv[2]); e = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]; f = f"data/dynamics/wb/stars_{n}_{k:03d}.parquet"
if os.path.exists(f): sys.exit()
q = f"""select source_id,ra,dec,l,b,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,parallax_pmra_corr,parallax_pmdec_corr,pmra_pmdec_corr,
 phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ag,mh,ruwe,astrometric_excess_noise,visibility_periods_used,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,
 radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,tentative_parallax_bias,astrometry_origin,astrometric_params,unreliable_astrometry,phot_variable_flag
 from gaiadr4.gaia_source where source_id>={e[k]} and source_id<{e[k+1]} and parallax>4 and parallax_over_error>20 and phot_g_mean_mag<17 and abs(b)>15"""
d = tap_async(q, poll=3, maxwait=800); d.to_parquet(f); print("wb", k, len(d), flush=True)
