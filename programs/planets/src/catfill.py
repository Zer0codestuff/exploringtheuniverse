"""Catalogue rows for stars that have epochs but no cached slice (the plane slices abort): explicit id lists"""
import sys; sys.path.insert(0, '.')
import pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
from gdr4.tap import tap
G = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,tentative_parallax_bias,radial_velocity,teff,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,nu_eff_used_in_astrometry,astrometry_origin"
s = pd.read_parquet('programs/planets/out/tr25f.parquet', columns=['sid']).sid.unique(); c = pd.read_parquet('programs/planets/out/cat.parquet'); m = np.sort(np.setdiff1d(s, c.index.values)); print(len(m))
def go(x):
    try: return tap(f"select {G} from gaiadr4.gaia_source where source_id in ({','.join(map(str, x))})", timeout=100)
    except Exception as e: print(str(e)[:100], flush=True)
with ThreadPoolExecutor(6) as ex: r = [x for x in ex.map(go, np.array_split(m, max(1, len(m) // 100))) if x is not None]
d = pd.concat(r); print('got', len(d), d.bp_rp.notna().sum()); print(d[['phot_g_mean_mag', 'bp_rp', 'parallax']].describe().round(2).to_string())
