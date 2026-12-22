"""Random sample of the DR4 stars that could show a black hole on a wide orbit: parent of the all-sky limit. Output bhw/parent.parquet"""
import sys, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap_async as T
import numpy as np
NT = 12 * 4 ** 7; tiles = np.sort(np.random.default_rng(7).choice(NT, 320, replace=False)); F = []                # HEALPix level 7
for k in np.array_split(tiles, 32):
    w = " or ".join(f"(source_id >= {int(i) << 45} and source_id < {(int(i) + 1) << 45})" for i in k)
    F.append(T(f"select source_id, l, b, parallax, parallax_error, phot_g_mean_mag, bp_rp, ruwe from gaiadr4.gaia_source where ({w}) and phot_g_mean_mag < 16 and parallax > 0.3 and parallax_over_error > 10", verbose=False)); print(len(F), len(F[-1]), flush=True)
d = pd.concat(F); d["weight"] = NT / len(tiles); d.to_parquet("data/dynamics/bhw/parent.parquet"); print(len(d), "weight", NT / len(tiles)); print(d.describe().T.to_string())
