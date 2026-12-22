"""Stars whose parallax is NULL in gaia_source (acceleration and poorly constrained orbits), with the single-star solution of all_source_astrometry. -> data/planets/halo/nullpool.parquet (parallax > 4, G < 16) and out/nullnear.parquet (parallax > 16.6, G < 18)"""
import sys, pandas as pd, time; sys.path.insert(0, '.'); from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
A = 'a.source_id,a.ra,a.dec,a.pmra,a.pmdec,a.parallax,a.parallax_error,a.ruwe as ruwe5,a.astrometric_matched_transits as mt5,a.visibility_periods_used as vp5,a.nu_eff_used_in_astrometry,a.pseudocolour,a.blended'; G = 'g.phot_g_mean_mag,g.bp_rp,g.ruwe,g.radial_velocity,g.radial_velocity_error,g.rv_nb_transits,g.astrometric_matched_transits,g.mh,g.teff,g.logg,g.ipd_frac_multi_peak,g.ipd_gof_harmonic_amplitude,g.phot_g_n_obs,g.astrometry_origin,g.ipd_frac_odd_win,g.tentative_parallax_bias'
N = 32; W = 12 * 4 ** 12 * 2 ** 35 // N
def get(lo, hi, c, depth=0):
    try: return tap.tap_async(f'select {A},{G} from gaiadr4.all_source_astrometry a join gaiadr4.gaia_source g on g.source_id=a.source_id where a.source_id between {lo} and {hi} and g.source_id between {lo} and {hi} and {c} and g.parallax is null', verbose=False)
    except Exception as e:
        print(lo, depth, str(e)[:100], flush=True); time.sleep(10)
        if depth > 3: raise
        w = (hi + 1 - lo) // 4; return pd.concat([get(lo + j * w, lo + (j + 1) * w - 1, c, depth + 1) for j in range(4)])
def run(c, p):
    t = time.time()
    def part(i): d = get(i * W, (i + 1) * W - 1, c); print(p[-18:], i, len(d), f'{time.time()-t:.0f}s', flush=True); return d
    with ThreadPoolExecutor(3) as ex: g = pd.concat(list(ex.map(part, range(N))), ignore_index=True)
    g.to_parquet(p); print('DONE', p, len(g), flush=True)
run('a.parallax>16.6 and a.parallax_over_error>10 and a.raw_g_mean_mag<18.3', 'programs/planets/out/nullnear.parquet')
run('a.parallax>4 and a.parallax_over_error>10 and a.raw_g_mean_mag<16.2', 'data/planets/halo/nullpool.parquet')
