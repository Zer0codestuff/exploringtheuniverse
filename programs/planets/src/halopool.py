"""Pool: DR4 parallax > 4, G < 16 -> data/planets/halo/pool.parquet (slices of source_id, so no slice comes near the row limits)"""
import sys, os, pandas as pd; sys.path.insert(0, '.'); from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
os.makedirs('data/planets/halo', exist_ok=True); N = 64; W = 12 * 4 ** 12 * 2 ** 35 // N
C = 'source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,radial_velocity,radial_velocity_error,rv_nb_transits,astrometric_matched_transits,mh,teff,logg,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude'
have = set(tap.tap("select top 1 * from gaiadr4.gaia_source").columns); C = ','.join(x for x in C.split(',') if x in have); print(C, flush=True)
def get(lo, hi, depth=0):
    try: d = tap.tap_async(f'select {C} from gaiadr4.gaia_source where parallax>4 and parallax_over_error>20 and phot_g_mean_mag<16 and source_id between {lo} and {hi}', verbose=False); assert len(d) < 2900000 and len(d) != 50000; return d
    except Exception as e:
        print(lo, str(e)[:80], flush=True)
        if depth > 3: raise
        w = (hi + 1 - lo) // 4; return pd.concat([get(lo + j * w, lo + (j + 1) * w - 1, depth + 1) for j in range(4)])
def part(i): d = get(i * W, (i + 1) * W - 1); print(i, len(d), flush=True); return d
with ThreadPoolExecutor(4) as ex: g = pd.concat(list(ex.map(part, range(N))), ignore_index=True)
g.to_parquet('data/planets/halo/pool.parquet'); print('pool', len(g))
