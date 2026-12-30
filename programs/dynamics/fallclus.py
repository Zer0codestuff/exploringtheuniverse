"""Goal L, rule 1: pairs inside clusters and moving groups. For every pair accepted by fallfit.prepare: number of stars within 2 pc on the sky, equal parallax (3 sigma, at least 3%) and tangential velocity within 2 km/s of star 2, against the same count 2 to 4 pc around in velocity (offset ring 6 to 8 km/s).
No direction is read. fallclus.py NPROC -> data/dynamics/fall/clus.npz (id1, id2, near, ring)"""
import sys, os, glob, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import fallfit as T, fallpairs as P
from scipy.spatial import cKDTree
from multiprocessing import Pool
D = T.D
def region(a):
    k, X = a; d = pd.concat([pd.read_parquet(f, columns=["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag"]) for f in glob.glob(D + f"gs/GaiaSource_{k}*.parquet")]); d = d[(d.phot_g_mean_mag < 18) & np.isfinite(d.pmra)]; r = P.tri(d.ra.values, d.dec.values)[0]; tr = cKDTree(r); i2, ra, de, plx, pa, pd_ = X; q = P.tri(ra, de)[0]; o = []
    p, e, m1, m2 = d.parallax.values, d.parallax_error.values, d.pmra.values, d.pmdec.values
    for j in range(len(ra)):
        n = np.array(tr.query_ball_point(q[j], 2 * plx[j] / 1000), int); n = n[np.abs(p[n] - plx[j]) < np.maximum(3 * e[n], .03 * plx[j])]; v = np.hypot(m1[n] - pa[j], m2[n] - pd_[j]) * P.K / plx[j]; o.append(((v < 2).sum(), ((v > 6) & (v < 8)).sum() / 7))
    return i2, np.array(o)
if __name__ == "__main__":
    I, N, ids = [], [], []
    for kind in (0, 1): c = T.prepare(kind, clus=False); r = c["shift"] == 0; ids.append(pd.DataFrame(dict(id2=c["id2"][r], ra=c["ra"][r], dec=c["dec"][r], plx=c["plx"][r])))
    q = pd.concat(ids).drop_duplicates("id2"); print(len(q), "pairs", flush=True)
    done = {}
    for f in glob.glob(D + "pairs/*.npz"):
        if "tmp" in f: continue
        z = np.load(f); k = os.path.basename(f)[:3]; m = q[q.id2.isin(z["id2"][z["shift"] == 0])]
        if len(m): done[k] = m
    def job(k):
        m = done[k]; d = pd.concat([pd.read_parquet(f, columns=["source_id", "pmra", "pmdec"], filters=[("source_id", "in", m.id2.tolist())]) for f in glob.glob(D + f"gs/GaiaSource_{k}*.parquet")]).drop_duplicates("source_id").set_index("source_id").loc[m.id2.values]; return k, (m.id2.values, m.ra.values, m.dec.values, m.plx.values, d.pmra.values, d.pmdec.values)
    with Pool(int(sys.argv[1]), maxtasksperchild=8) as p:
        for i, o in p.imap_unordered(region, (job(k) for k in done)): I.append(i); N.append(o)
    I, N = np.concatenate(I), np.concatenate(N); np.savez(D + "clus_tmp.npz", id2=I, near=N[:, 0], ring=N[:, 1]); os.replace(D + "clus_tmp.npz", D + "clus.npz"); x = N[:, 0] - N[:, 1]; print("neighbours in excess: quantiles", np.percentile(x, [5, 25, 50, 75, 90, 95, 98, 99, 100]).round(1)); print("share above 5, 10, 20, 50:", [(x > t).mean().round(4) for t in (5, 10, 20, 50)])
