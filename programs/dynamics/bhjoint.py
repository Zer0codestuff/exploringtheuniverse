"""Joint velocity + astrometry fits of the best wide black hole candidates among the DPAC acceleration stars. Output bhw/joint.parquet"""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, joint_run as JR
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/bhw/"; q = pd.read_parquet(D + "fit.parquet"); q = q[(q.n >= 25) & (q.red < 1.2) & (q.jit < .15) & (q.e < .93)]; q = q[(q.Amin > .57) | (q.A > 1.3) & (q.Amin > .5)].sort_values("Amin", ascending=False)
if __name__ == "__main__":
    rv = JR.rvs(q.source_id.astype("int64").tolist(), D + "rv.parquet", 2); g = {k: d for k, d in rv.groupby("source_id") if d.radial_velocity.notna().sum() >= 5}; Z = [(int(r.source_id), r.plxo, 1.0, J.rvget(g[r.source_id])) for r in q.itertuples() if r.source_id in g]; print(len(q), "selected", len(Z), "with velocities", flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: r = pd.DataFrame(list(ex.map(JR.go, Z)))
    r = r.merge(q[["source_id", "Amin", "Pmin"]].rename(columns=dict(Pmin="Pm")), on="source_id"); r.to_parquet(D + "joint.parquet"); r["evr"] = [np.median(z[3][2]) for z in Z]
    print(r.sort_values("A1_lo", ascending=False)[["source_id", "n", "nrv", "evr", "plx", "P_lo", "P", "P_hi", "e", "f_lo", "f", "f_hi", "rvj", "K", "Amin", "A_lo", "A", "A_hi", "A1_lo", "A1", "dlnl_dark"]].head(30).round(2).to_string())
