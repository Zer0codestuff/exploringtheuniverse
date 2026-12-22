"""Faint third stars (17 < G < 20.5) and DPAC resolved pairs within 250 pc. Usage: pull_wb2.py faint|rpair K N"""
import os, sys
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
from gdr4.tap import tap_async
w, k, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); e = [int(i * 12 * 4**12 / n) * 2**35 for i in range(n + 1)]; f = f"data/dynamics/wb/{w}_{n}_{k:03d}.parquet"
if os.path.exists(f): sys.exit()
q = {"faint": f"""select source_id,l,b,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag from gaiadr4.gaia_source where source_id>={e[k]} and source_id<{e[k+1]}
 and parallax>3.7 and parallax_over_error>5 and phot_g_mean_mag>=17 and phot_g_mean_mag<20.5 and abs(b)>14.5""",
 "rpair": f"""select source_id,source_id_secondary,separation,separation_au,parallax,parallax_error,solution_type,tuwe_primary,tuwe_secondary from gaiadr4.nss_resolved_pair where source_id>={e[k]} and source_id<{e[k+1]} and parallax>3.8"""}[w]
d = tap_async(q, poll=3, maxwait=800); d.to_parquet(f); print(w, k, len(d), flush=True)
