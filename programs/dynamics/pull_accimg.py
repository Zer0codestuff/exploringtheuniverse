"""All DPAC acceleration solutions with G < 13.2, with image and epoch flags. Usage: pull_accimg.py K N"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))); from gdr4.tap import tap_async
k, n = int(sys.argv[1]), int(sys.argv[2]); e = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]; f = f"data/dynamics/accimg/acc_{n}_{k:03d}.parquet"
if os.path.exists(f): sys.exit()
A = "source_id,ra,dec,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,solution_type,significance,gof,tuwe,astrometric_jitter,ref_flux_g,flux_factor_cms_vim,acceleration_ra,acceleration_ra_error,acceleration_dec,acceleration_dec_error,derivative_acceleration_ra,derivative_acceleration_ra_error,derivative_acceleration_dec,derivative_acceleration_dec_error,flags,blended".split(",")
d = tap_async(f"select {','.join('a.'+c for c in A)}, f.has_residual_image, f.has_epoch_image, f.sea_env_flag, f.has_epoch_rv, f.non_single_star, g.phot_g_mean_mag, g.bp_rp, g.radial_velocity, g.radial_velocity_error, g.ruwe, g.ipd_gof_harmonic_amplitude, g.ipd_gof_harmonic_phase, g.ipd_frac_multi_peak, g.phot_bp_n_obs from gaiadr4.nss_acceleration_astro as a join gaiadr4.all_source_flags as f on a.source_id=f.source_id join gaiadr4.gaia_source as g on a.source_id=g.source_id where a.source_id>={e[k]} and a.source_id<{e[k+1]} and f.source_id>={e[k]} and f.source_id<{e[k+1]} and g.source_id>={e[k]} and g.source_id<{e[k+1]} and g.phot_g_mean_mag<13.2", poll=3, maxwait=900)
assert len(d) < 50000, "truncated"; d.to_parquet(f); print(k, len(d), flush=True)
