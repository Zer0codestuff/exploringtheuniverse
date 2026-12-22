"""joint.py on a list: joint_run.py vol|bhw NPROC. Epoch velocities from the bulk RvsEpochParametersSingle files, cached in one parquet per run."""
import sys, os, glob, time, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import joint as J, bulkrows as K
from concurrent.futures import ProcessPoolExecutor
D = J.C.ROOT + "/data/dynamics/"
RC = "source_id radial_velocity radial_velocity_error obs_time_rv obs_time_bary_corr rv_assumed_sb2 rv_outlier_probability outlier_status".split()


def rvs(ids, o, nproc):
    q = pd.read_parquet(o) if os.path.exists(o) else pd.DataFrame(dict(source_id=np.array([], dtype='int64'))); new = [i for i in ids if i not in set(q.source_id)]
    if new: d = K.rows(K.RVS, new, RC, nproc); d = pd.concat([d, pd.DataFrame(dict(source_id=np.array([i for i in new if i not in set(d.source_id)], dtype='int64')))]); q = pd.concat([q, d], ignore_index=True) if len(q) else d; q.to_parquet(o)
    return q


def go(a):
    sid, plx, M1, rv = a
    try: return J.fit(sid, plx, M1, rv)[0]
    except Exception as e: return dict(source_id=sid, err=repr(e)[:90])


def run(L, rvfile, out, nproc):
    q = rvs([x[0] for x in L], rvfile, 1); g = {k: d for k, d in q.groupby("source_id")}; e = np.empty(0); Z = [(s, p, m, J.rvget(g[s]) if s in g else (e, e, e)) for s, p, m in L]; t = time.time()
    with ProcessPoolExecutor(nproc) as ex: r = pd.DataFrame(list(ex.map(go, Z)))
    r.to_parquet(out); print(len(r), "%.0fs" % (time.time() - t), flush=True); return r


if __name__ == "__main__":
    if sys.argv[1] == "vol":
        t = pd.read_parquet(D + "vol/tiorb.parquet"); t = t[(t.Alo > .4) & ((t.P < .93) | (t.P > 1.08)) & (t.P > 3)]; print(len(t), "stars"); run([(int(r.source_id), r.plx, r.M1) for r in t.itertuples()], D + "vol/rv.parquet", D + "vol/joint.parquet", int(sys.argv[2]))
