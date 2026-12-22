"""All DR4 stars with parallax > 3.33 mas, G < 15 (for matching TESS and VSX eclipsing binaries, and as control pool). -> data/planets/eb/near.parquet"""
import sys, pandas as pd; sys.path.insert(0, ".")
from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
N = 48; W = 12 * 4 ** 12 * 2 ** 35 // N
Q = "select source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,astrometric_excess_noise,radial_velocity,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude from gaiadr4.gaia_source where parallax>3.33 and phot_g_mean_mag<15 and source_id between %d and %d"
def get(lo, hi, depth=0):
    """a chunk that the archive aborts is split in four"""
    try: return tap.tap_async(Q % (lo, hi))
    except Exception:
        if depth > 3: raise
        w = (hi + 1 - lo) // 4; return pd.concat([get(lo + j * w, lo + (j + 1) * w - 1, depth + 1) for j in range(4)])
def part(i): return get(i * W, (i + 1) * W - 1)
with ThreadPoolExecutor(4) as ex: g = pd.concat(list(ex.map(part, range(N))), ignore_index=True)
g.to_parquet("data/planets/eb/near.parquet"); print("near", len(g))
