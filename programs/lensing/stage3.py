"""Stage 3: joint astrometry + photometry test of stage-2 survivors, real lens (sg=+1) against the mirror lens (sg=-1).
Usage: stage3.py cand.parquet out.parquet nproc     cand needs source_id, file, i and the r_* columns of stage 2; photometry from phot.fetch."""
import os, sys, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, joint, phot, ephem
JN = "c ca cp t0 tE u0 phi piE thE plx G0 c0 noise rms k ek".split()
def arrays(d, i, ra, de, ph):
    """Time-sorted clean astrometry and matching photometry of source i of a decoded file."""
    j = np.arange(d["o"][i], d["o"][i + 1]); bad = d["t"][j[(d["q"][j] & 96) != 0]]; j = j[(d["q"][j] & 96) == 0]; j = j[np.argsort(d["t"][j])]
    ph = ph[np.isfinite(ph.m) & np.isfinite(ph.e) & (ph.e > 0) & (ph.e < .5)]
    if len(bad) and len(ph): ph = ph[np.abs(ph.t.values[:, None] - bad[None]).min(1) > 700 / ephem.YR]
    t = ph.t.values.astype(float); pE, pN = ephem.factors(t * ephem.YR + ephem.TREF, ra, de)
    return [d[c][j].astype(float) for c in ("t", "th", "w", "s", "x", "fw", "pE", "pN")] + [t, ph.m.values.astype(float), ph.e.values.astype(float), pE, pN]
def work(a):
    nm, g = a; d, s = store.load(nm); out = []
    for r in g.itertuples():
        try: ph = phot.load(r.source_id)
        except Exception: continue
        A = arrays(d, r.i, s.ra0[r.i], s.dec0[r.i], ph)
        if len(A[8]) < 15: continue
        st = joint.starts([(r.r_t0, r.r_tE, r.r_u0, r.r_phi, r.r_piE)]); out.append(np.r_[r.source_id * 0. + r.Index, len(A[8]), joint.joint(*A, 1., st), joint.joint(*A, -1., st)])
    return np.array(out).reshape(-1, 34)
if __name__ == "__main__":
    c = pd.read_parquet(sys.argv[1]).reset_index(drop=True); c["i"] = c.i.astype(int); T0 = time.time()
    with mp.get_context("spawn").Pool(int(sys.argv[3])) as p: O = np.vstack(list(p.imap_unordered(work, list(c.groupby("file")), chunksize=4)))
    o = pd.DataFrame(O[:, 1:], columns=["nph"] + ["p_" + x for x in JN] + ["m_" + x for x in JN], index=O[:, 0].astype(int)); c.join(o, how="inner").to_parquet(sys.argv[2]); print(len(c), "->", len(o), f"{time.time()-T0:.0f} s")
