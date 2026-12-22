"""All catalogue inputs, queried in parallel (the archive has high latency per query). Output: programs/planets/out/*.parquet"""
import sys; sys.path.insert(0, '.')
import os, time, traceback
from concurrent.futures import ThreadPoolExecutor
from gdr4.tap import tap_async, tap
O = 'programs/planets/out/'
G = """g.source_id,g.ra,g.dec,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.phot_g_mean_mag,g.bp_rp,g.astrometry_origin,g.ruwe,
g.tentative_parallax_bias,g.radial_velocity,g.radial_velocity_error,g.astrometric_matched_transits,g.ipd_frac_multi_peak,g.ipd_frac_odd_win,
g.ipd_gof_harmonic_amplitude,g.blended,g.pseudocolour,g.nu_eff_used_in_astrometry,g.teff"""
Q = {
 'cand': "select * from gaiadr4.gaia_exoplanet_candidates",
 'nsd': "select * from gaiadr4.nearest_stars_dynamics",
 'cols': "select table_name,column_name,unit from tap_schema.columns where table_name like 'gaiadr4.nss_%' or table_name like 'gaiadr4.rv_con%' or table_name like 'gaiadr4.spurious%' or table_name like 'gaiadr4.vari_rot%' or table_name like 'gaiadr4.rv_com%'",
}
for k, (a, b) in enumerate([(60, 2000), (50, 60), (45, 50), (40, 45)]):
    Q[f'near25_{k}'] = f"select {G} from gaiadr4.gaia_source g where g.parallax>{a} and g.parallax<={b} and g.parallax_over_error>20 and g.phot_g_mean_mag<18"
for k, (a, b) in enumerate([(30, 40), (24, 30), (20, 24), (18, 20), (16.6, 18)]):
    Q[f'wd60_{k}'] = f"select {G} from gaiadr4.gaia_source g where g.parallax>{a} and g.parallax<={b} and g.parallax_over_error>20 and g.phot_g_mean_mag<17.2 and g.phot_g_mean_mag>11 and g.bp_rp<1.7"
for t in ['nss_masses', 'nss_masses_supp']:
    Q[t] = f"select n.* from gaiadr4.{t} n join gaiadr4.gaia_source g on g.source_id=n.source_id where g.parallax>16"
for t in ['nss_two_body_orbit', 'nss_two_body_orbit_supp', 'nss_multiple_orbits', 'nss_multiple_orbits_supp', 'nss_acceleration_astro', 'nss_acceleration_astro_supp']:
    Q[t] = f"select * from gaiadr4.{t} where parallax>16"
Q['rot'] = "select n.source_id,n.best_rotation_period,n.best_rotation_period_error,n.best_rotation_period_fap,n.cycle_period from gaiadr4.vari_rotation_modulation n join gaiadr4.gaia_source g on g.source_id=n.source_id where g.parallax>40 and g.parallax_over_error>20 and g.phot_g_mean_mag<18"
Q['spur'] = "select n.* from gaiadr4.spurious_signal n join gaiadr4.gaia_source g on g.source_id=n.source_id where g.parallax>40 and g.parallax_over_error>20 and g.phot_g_mean_mag<18"
for t in ['rv_combined_orbital_solutions', 'rv_constrained_multiple_systems', 'rv_constrained_single_systems']:
    Q[t] = f"select * from gaiadr4.{t}"


def go(k):
    p = O + k + '.parquet'
    if os.path.exists(p): return
    t = time.time()
    try:
        d = tap_async(Q[k], verbose=False); d.to_parquet(p); print(k, len(d), f'{time.time()-t:.0f}s', flush=True)
    except Exception as e:
        print('FAIL', k, str(e)[:300], flush=True)


if __name__ == '__main__':
    ks = sys.argv[1:] or list(Q)
    with ThreadPoolExecutor(8) as ex: list(ex.map(go, ks))
