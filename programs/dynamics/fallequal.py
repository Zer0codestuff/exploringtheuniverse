"""Goal L, null of rule 4: living pairs of equal brightness (|Delta G| < 0.3, within 500 pc) with random labels must give zero. Same window as fallpairs.py, kind 2, real pairs only (moved copies for the chance share: every fourth star 1, as for kind 1).
fallequal.py NPROC -> data/dynamics/fall/equal/<region>.npz. Regions whose pair file exists are done; the others wait for the next call."""
import sys, os, glob, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]; os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mlr, fallpairs as P
from scipy.spatial import cKDTree
from multiprocessing import Pool
D = "data/dynamics/fall/"; O = D + "equal/"


def region(k):
    o = O + k + ".npz"
    if os.path.exists(o): return k, "done before"
    d = pd.concat([pd.read_parquet(f, filters=[("parallax", ">", 2 * .8)]) for f in sorted(glob.glob(D + f"gs/GaiaSource_{k}*.parquet"))], ignore_index=True).drop_duplicates("source_id"); d = d[np.isfinite(d.phot_g_mean_mag) & np.isfinite(d.pmra) & np.isfinite(d.bp_rp) & (d.parallax > 2)]; MG = (d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100)).values; col = d.bp_rp.values
    ok = ~(MG > 3.25 * col + 9.63) & ~((MG > 2.9 * col + 7.5) & (MG > 5)); q = d[ok]; MG = MG[ok]; g = np.random.default_rng(abs(hash(("equal", int(k, 36)))) % 2 ** 32)
    A = dict(id=q.source_id.values, ra=q.ra.values, dec=q.dec.values, plx=q.parallax.values, eplx=q.parallax_error.values, pmra=q.pmra.values, pmdec=q.pmdec.values, epmra=q.pmra_error.values, epmdec=q.pmdec_error.values, rv=q.radial_velocity.astype("f8").values, G=q.phot_g_mean_mag.values, MG=MG, M=np.clip(mlr.mass(MG), .08, 1.5))
    r, e, n = P.tri(A["ra"], A["dec"]); T = cKDTree(r); w = g.choice(len(r), min(4000, len(r)), replace=False); dq = T.query(r[w], 60)[0][:, -1]; A["dens"] = (np.log10(60 / (np.pi * np.median(dq[cKDTree(r[w]).query(r, 5)[1]], 1) ** 2) * (np.pi / 180) ** 2)).astype("f4"); R = []
    for z in range(9):
        if z == 0: B, x, e_, n_ = A, r, e, n
        else:
            m = A["id"] % 4 == 0; B = {c: v[m] for c, v in A.items()}; t = np.radians(45 * (z - 1)); u = np.radians(1.5); x = r[m] * np.cos(u) + (e[m] * np.sin(t) + n[m] * np.cos(t)) * np.sin(u); x /= np.linalg.norm(x, axis=1)[:, None]; _, e_, n_ = P.tri(np.degrees(np.arctan2(x[:, 1], x[:, 0])), np.degrees(np.arcsin(x[:, 2])))
        c = P.select(B, A, x, e_, n_, r, e, n, 2, z); o_ = np.abs(c["G1"] - c["G2"]) < .3
        if z == 0: o_ &= c["id1"] < c["id2"]
        c = {a: v[o_] for a, v in c.items()}; f = np.where(g.random(len(c["s"])) < .5, 1, -1).astype("f4")      # random labels
        for a in ("sealed_x", "sealed_y"): c[a] = c[a] * f
        R.append(c)
    c = {a: np.concatenate([v[a] for v in R]) for a in R[0]}; np.savez(o[:-4] + "_tmp.npz", nwd=0, nl=len(q), **c); os.replace(o[:-4] + "_tmp.npz", o); return k, int((c["shift"] == 0).sum()), int((c["shift"] > 0).sum())


if __name__ == "__main__":
    os.makedirs(O, exist_ok=True); t = time.time(); L = sorted(os.path.basename(f)[:-4] for f in glob.glob(P.O + "*.npz") if "tmp" not in f)
    with Pool(int(sys.argv[1]), maxtasksperchild=8) as p:
        for r in p.imap_unordered(region, L): print(*r, "%.0fs" % (time.time() - t), flush=True)
