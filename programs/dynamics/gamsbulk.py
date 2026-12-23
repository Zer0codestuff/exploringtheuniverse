"""Epoch velocities (all) and raw golden epochs (G < 16) of the dark GAMS companions from the bulk store"""
import sys; sys.path[:0] = ["programs/dynamics", "."]
import gamsfit as G, joint_run as R, cdnraw
if __name__ == "__main__":
    d = G.sample(); r = d[d.radial_velocity.notna()].source_id.tolist(); q = R.rvs(r, "data/dynamics/light/gams_rv.parquet", 3); print("velocities", len(r), q[q.radial_velocity.notna()].source_id.nunique(), flush=True)
    a = d[d.phot_g_mean_mag < 15.99].sort_values("m2", key=lambda s: (s - 1.05).abs()).source_id.tolist(); print("raw epochs", len(a), flush=True); cdnraw.fetch(a, 3); print("DONE")
