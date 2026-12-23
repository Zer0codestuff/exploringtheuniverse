"""Side job: raw epochs, epoch velocities, DR4 solutions and photometry of the triples of data/lensing/odd_all.parquet (selection in data/dynamics/odd2.parquet)"""
import sys, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import cdnraw, joint_run; from gdr4 import tap
q = pd.read_parquet("data/dynamics/odd2.parquet"); I = q.source_id.tolist(); O = "data/dynamics/tri/"; import os; os.makedirs(O, exist_ok=True); s = ",".join(map(str, I))
for t in ("nss_two_body_orbit",): tap.tap(f"select * from gaiadr4.{t} where source_id in ({s})").to_parquet(O + "nss2.parquet")
tap.tap(f"select source_id, solution_type, significance from gaiadr4.nss_acceleration_astro where source_id in ({s})").to_parquet(O + "nssa.parquet")
tap.tap(f"select source_id, ra, dec, parallax, parallax_error, pmra, pmdec, phot_g_mean_mag as g, bp_rp, ruwe, radial_velocity, rv_nb_transits from gaiadr4.gaia_source where source_id in ({s})").to_parquet(O + "gs.parquet"); print("tap done", flush=True)
cdnraw.fetch(I, 2); print("epochs", flush=True); joint_run.rvs(I, O + "rv.parquet", 2); print("rv")
