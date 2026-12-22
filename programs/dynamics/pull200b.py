"""Parents of goal D that gaia_source hides: null parallax there, single-star solution in all_source_astrometry. parallax 4.3 to 11.5 mas, G < 16. Output vol/p200null.parquet"""
import sys, time, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap_async
o = []; N = 24
for k in range(N):
    a, b = (int(i * 12 * 4**12 / N) * 2**35 for i in (k, k + 1))
    for t in range(4):
        try: d = tap_async(f"select a.source_id, a.ra, a.dec, a.parallax, a.parallax_error, a.pmra, a.pmdec, a.ruwe, a.raw_g_mean_mag, g.phot_g_mean_mag, g.bp_rp from gaiadr4.all_source_astrometry as a join gaiadr4.gaia_source as g on a.source_id = g.source_id where a.source_id >= {a} and a.source_id < {b} and a.parallax between 4.3 and 11.5 and a.raw_g_mean_mag < 16.1 and g.parallax is null", poll=4, maxwait=1200, verbose=False); o.append(d); print(k, len(d), flush=True); break
        except Exception as e: print(k, repr(e)[-80:], flush=True); time.sleep(10)
    else: raise SystemExit("archive")
pd.concat(o).to_parquet("data/dynamics/vol/p200null.parquet"); print("total", sum(map(len, o)))
