"""Photometry and gaia_source parallax of every star with an acceleration solution and parallax > 4.9 mas -> vol/accphot.parquet"""
import sys, time, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap_async
E = [4.9, 5.2, 5.6, 6, 6.5, 7, 8, 9.5, 12, 20, 1000]; o = []
for lo, hi in zip(E[:-1], E[1:]):
    for t in range(6):
        try: d = tap_async(f"select o.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax as plx_gs, g.phot_g_mean_mag, g.bp_rp, g.ruwe from gaiadr4.nss_acceleration_astro as o join gaiadr4.gaia_source as g on o.source_id = g.source_id where o.parallax >= {lo} and o.parallax < {hi}", poll=4, maxwait=1500, verbose=False); o.append(d); print(lo, len(d), flush=True); break
        except Exception as e: print(lo, repr(e)[-80:], flush=True); time.sleep(20)
    else: raise SystemExit("archive")
pd.concat(o).to_parquet("data/dynamics/vol/accphot.parquet"); print("total", sum(map(len, o)))
