"""Volume-limited host sample for the dark-companion search: every DR4 source with G < 13 and parallax > 8 mas in all_source_astrometry. Usage: pull_vol.py K N"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))); from gdr4.tap import tap_async
k, n = int(sys.argv[1]), int(sys.argv[2]); e = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]; f = f"data/dynamics/vol/vol_{n}_{k:03d}.parquet"
if os.path.exists(f): sys.exit()
A = "source_id ra dec l b parallax parallax_error pmra pmra_error pmdec pmdec_error raw_g_mean_mag ruwe tentative_parallax_bias in_gaia_source ipd_frac_multi_peak ipd_gof_harmonic_amplitude ipd_gof_harmonic_phase visibility_periods_used spurious_class".split()
d = tap_async(f"select {','.join('a.'+c for c in A)}, g.phot_g_mean_mag, g.bp_rp, g.astrometry_origin, g.radial_velocity, g.radial_velocity_error, g.rv_renormalised_gof, g.rv_nb_transits, f.non_single_star, f.has_residual_image, f.has_epoch_astrometry, f.sea_env_flag from gaiadr4.all_source_astrometry as a join gaiadr4.all_source_flags as f on a.source_id=f.source_id left outer join gaiadr4.gaia_source as g on a.source_id=g.source_id where a.source_id>={e[k]} and a.source_id<{e[k+1]} and f.source_id>={e[k]} and f.source_id<{e[k+1]} and a.parallax>8 and a.raw_g_mean_mag<13", poll=3, maxwait=900)
assert len(d) < 50000, "truncated"; d.to_parquet(f); print(k, len(d), flush=True)
