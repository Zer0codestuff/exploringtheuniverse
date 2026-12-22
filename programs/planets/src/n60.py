"""60 pc catalogue (G < 17.5, parallax S/N > 20) in source_id slices -> out/n60.parquet"""
import sys; sys.path.insert(0, '.')
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from gdr4.tap import tap_async
G = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,ruwe,tentative_parallax_bias,radial_velocity,teff,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,nu_eff_used_in_astrometry,astrometry_origin"
S = 5 * 10 ** 17
def go(k):
    lo = f"source_id>={k*S} and " if k else ''
    for a in range(8):
        try: return tap_async(f"select {G} from gaiadr4.gaia_source where parallax>16 and parallax_over_error>20 and phot_g_mean_mag<17.5 and {lo}source_id<{(k+1)*S}", verbose=False)
        except RuntimeError as e: print(k, str(e)[:60], flush=True)
with ThreadPoolExecutor(1) as ex: r = list(ex.map(go, range(14)))
d = pd.concat(r, ignore_index=True); d.to_parquet('programs/planets/out/n60.parquet'); print(len(d), (d.parallax > 40).sum())
