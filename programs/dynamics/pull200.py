"""Parents of goal D: FGK dwarfs at 100 to 200 pc, G < 16, from the archive in 96 sky chunks. Output data/dynamics/vol/p200/NN.parquet"""
import os, sys, time; sys.path[:0] = ["."]
from gdr4.tap import tap_async
N = 96; O = "data/dynamics/vol/p200"; os.makedirs(O, exist_ok=True)
import pandas as pd
Q = lambda a, b: tap_async(f"select source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, radial_velocity from gaiadr4.gaia_source where source_id >= {a} and source_id < {b} and parallax between 5 and 10 and phot_g_mean_mag < 16", cache=False, poll=4, maxwait=900, verbose=False)
def get(a, b, depth=0):
    """dense fields abort at the archive: split them in four"""
    try: return Q(a, b)
    except Exception as e:
        if depth == 3: raise
        w = (b - a) // 4; return pd.concat([get(a + i * w, a + (i + 1) * w if i < 3 else b, depth + 1) for i in range(4)], ignore_index=True)
for r in range(4):
    for k in range(N):
        f = f"{O}/{k:02d}.parquet"
        if os.path.exists(f): continue
        a, b = (int(i * 12 * 4**12 / N) * 2**35 for i in (k, k + 1))
        try: d = get(a, b); d.to_parquet(f); print(k, len(d), flush=True)
        except Exception as e: print(k, "fail", repr(e)[-90:], flush=True); time.sleep(15)
