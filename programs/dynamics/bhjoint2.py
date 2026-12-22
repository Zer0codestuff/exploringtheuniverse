"""Velocities + astrometry for every quality acceleration star with best A > 0.8 and G_RVS < 12.5 (bhw/rvsel.parquet). Output bhw/joint2.parquet"""
import sys, os, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint as J, joint_run as JR
from concurrent.futures import ProcessPoolExecutor
D = "data/dynamics/bhw/"


def go(z):
    try:
        o, H = J.fit(z[0], z[1], 1., z[3], ns=1500, nstart=8); o["jit"] = np.exp(np.median(H[:, 10])); return o
    except Exception as e: return dict(source_id=z[0], err=repr(e)[:80])


if __name__ == "__main__":
    q = pd.read_parquet(D + "rvsel.parquet"); f = D + "rv_all.parquet"; t0 = time.time()
    rv = JR.rvs(q.source_id.astype("int64").tolist(), f, 3); print("rv", len(rv), "%.0fs" % (time.time() - t0), flush=True)
    g = {k: d for k, d in rv.groupby("source_id") if d.radial_velocity.notna().sum() >= 5}; Z = [(int(r.source_id), r.plxo, 1.0, J.rvget(g[r.source_id])) for r in q.itertuples() if r.source_id in g]; print(len(q), "selected", len(Z), "with velocities", flush=True); R = []
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for k, o in enumerate(ex.map(go, Z)):
            R.append(o)
            if k % 50 == 49: pd.DataFrame(R).to_parquet(D + "joint2.parquet"); print(k + 1, "%.0fs" % (time.time() - t0), flush=True)
    pd.DataFrame(R).to_parquet(D + "joint2.parquet"); print("done", len(R), "%.0fs" % (time.time() - t0))
