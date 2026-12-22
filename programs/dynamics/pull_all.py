"""Census pools from the all-source DR4 tables, for stars not usable in gaia_source. Usage: pull_all.py rvs|norv K N
rvs : every source with an RVS velocity (single or systemic) and 5p astrometry anywhere in DR4 whose straight line passes within 10 pc
norv: slow movers without any valid DR4 velocity, 4740 pm/plx^2 < 300 km/s pc, to be matched with external velocities"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))); from gdr4.tap import tap_async
w, k, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); e = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]; f = f"data/dynamics/census/{w}_{n}_{k:03d}.parquet"; os.makedirs("data/dynamics/census", exist_ok=True)
if os.path.exists(f): sys.exit()
A = "a.source_id,a.ra,a.dec,a.l,a.b,a.parallax,a.parallax_error,a.pmra,a.pmra_error,a.pmdec,a.pmdec_error,a.parallax_pmra_corr,a.parallax_pmdec_corr,a.pmra_pmdec_corr,a.raw_g_mean_mag,a.ruwe,a.tentative_parallax_bias,a.astrometric_params,a.in_gaia_source,a.ipd_frac_multi_peak,a.ipd_gof_harmonic_amplitude,a.unreliable_astrometry,a.blended,a.quality_flag,a.sea_env_flag,a.spurious_class,a.visibility_periods_used"
q = {"rvs": f"""select {A}, r.radial_velocity_single, r.radial_velocity_single_error, r.radial_velocity_single_is_valid, r.radial_velocity_sys, r.radial_velocity_sys_error, r.has_systemic_rv, r.grvs_mag, r.rv_nb_transits, r.rv_expected_sig_to_noise, r.rv_amplitude_robust, r.rv_invalid_reason, r.fraction_double_lined
 from gaiadr4.all_source_astrometry as a join gaiadr4.all_source_rvs as r on a.source_id=r.source_id where a.source_id>={e[k]} and a.source_id<{e[k+1]} and r.source_id>={e[k]} and r.source_id<{e[k+1]} and a.parallax>0.5 and a.parallax_over_error>4 and (r.radial_velocity_single_is_valid='true' or r.has_systemic_rv='true' or (r.radial_velocity_single is not null and r.rv_expected_sig_to_noise>2))
 and (4740.47*a.pm/(a.parallax*a.parallax) < 10*(abs(r.radial_velocity_single)+5) or 4740.47*a.pm/(a.parallax*a.parallax) < 10*(abs(r.radial_velocity_sys)+5))""",
 "norv": f"""select {A} from gaiadr4.all_source_astrometry as a where a.source_id>={e[k]} and a.source_id<{e[k+1]} and a.parallax>1 and a.parallax_over_error>10 and 4740.47*a.pm/(a.parallax*a.parallax) < 300 and a.raw_g_mean_mag<18"""}[w]
d = tap_async(q, poll=3, maxwait=1500); assert len(d) < 50000, "truncated"; d.to_parquet(f); print(w, k, len(d), int((d.in_gaia_source.astype(str) != "true").sum()), flush=True)
