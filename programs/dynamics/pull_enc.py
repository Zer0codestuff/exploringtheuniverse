"""Pull DR4 stars whose straight-line path passes within 10 pc of the Sun, in healpix-split async jobs.
Usage: pull_enc.py PART NPART   (each part is cached by gdr4.tap, so reruns are free)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from gdr4.tap import tap_async
k, n = int(sys.argv[1]), int(sys.argv[2])
edge = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]          # source_id = healpix12 * 2^35
cols = """source_id,ra,dec,l,b,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,parallax_pmra_corr,parallax_pmdec_corr,
pmra_pmdec_corr,radial_velocity,radial_velocity_error,rv_nb_transits,rv_expected_sig_to_noise,grvs_mag,phot_g_mean_mag,bp_rp,ruwe,
tentative_parallax_bias,astrometric_params,astrometry_origin,radial_velocity_origin,rv_single_outlier_probability,rv_renormalised_gof,
ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used,unreliable_astrometry,fraction_double_lined"""
q = f"""select {cols} from gaiadr4.gaia_source where source_id >= {edge[k]} and source_id < {edge[k+1]}
and radial_velocity is not null and parallax > 0.5
and 4740.47*pm/(parallax*parallax) < 10*sqrt(radial_velocity*radial_velocity + 22.4721*pm*pm/(parallax*parallax))"""
d = tap_async(q, poll=4, maxwait=1700)
d.to_parquet(f"data/dynamics/enc_{n}_{k:02d}.parquet"); print("part", k, len(d), flush=True)
