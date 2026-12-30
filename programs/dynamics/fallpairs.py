"""Goal L, DR4 list, step 2: wide pairs in the frozen window (LOG.md 2026-12-29 20:51), and the same search with the first star moved on the sky (chance pairs).
fallpairs.py NPROC -> data/dynamics/fall/pairs/<region>.npz   kind 0: white dwarf (star 1) + living star (star 2); kind 1: brighter living star (1) + fainter (2), Delta M_G > 1, within 500 pc.
shift 0 = real, 1..8 = moved by 1.5 degrees in 8 directions (living pairs: every fourth star 1 only). The direction between the stars is written as a sealed column that no script reads before the nulls pass."""
import sys, os, glob, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]; os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import mlr
from scipy.spatial import cKDTree
from multiprocessing import Pool
D = "data/dynamics/fall/"; O = D + "pairs/"; K = 4.740470463; SMAX, SMIN = 5e4, 3e3; AS = np.pi / 180 / 3600


def tri(ra, de): a, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], np.c_[-np.sin(a), np.cos(a), 0 * a], np.c_[-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)]


def match(A, B, r1, e1, n1, r2):
    """pairs (i, j) of A and B inside the window; r1 may be moved. Works in shells of parallax"""
    out = []; p1, p2 = A["plx"], B["plx"]; lo = 1.25
    while lo < p1.max():
        hi = lo * 1.3; i = np.where((p1 >= lo) & (p1 < hi))[0]; j = np.where((p2 > lo * .45) & (p2 < hi * 1.9))[0]
        if len(i) and len(j):
            T = cKDTree(r2[j])
            for k in range(0, len(i), 60000):
                q = i[k:k + 60000]; m = cKDTree(r1[q]).sparse_distance_matrix(T, SMAX * hi / 1000 * AS, output_type="ndarray"); a, b, th = q[m["i"]], j[m["j"]], m["v"]; s = th / AS * 1000 / p1[a]; o = (s < SMAX) & (s > SMIN) & (np.abs(p1[a] - p2[b]) < 3 * np.hypot(A["eplx"][a], B["eplx"][b])); out.append((a[o], b[o], th[o]))
        lo = hi
    return [np.concatenate(x) for x in zip(*out)] if out else [np.zeros(0, int), np.zeros(0, int), np.zeros(0)]


def select(A, B, r1, e1, n1, r2, e2, n2, kind, shift):
    a, b, th = match(A, B, r1, e1, n1, r2); o = A["id"][a] != B["id"][b]
    if kind == 1: o &= B["MG"][b] - A["MG"][a] > 1
    a, b, th = a[o], b[o], th[o]
    w = 1 / np.c_[A["eplx"][a], B["eplx"][b]] ** 2; plx = (A["plx"][a] * w[:, 0] + B["plx"][b] * w[:, 1]) / w.sum(1); s = th / AS * 1000 / plx; k = K / plx
    # motion of star 2 if it had the space velocity of star 1; unknown radial velocity: 0 +- 40 km/s
    rv = np.where(np.isfinite(A["rv"][a]), A["rv"][a], B["rv"][b]); no = ~np.isfinite(rv); rv = np.where(no, 0., rv)
    V = (A["pmra"][a] * k)[:, None] * e1[a] + (A["pmdec"][a] * k)[:, None] * n1[a] + rv[:, None] * r1[a]; dx, dy = (B["pmra"][b] * k - (V * e2[b]).sum(1)), (B["pmdec"][b] * k - (V * n2[b]).sum(1)); dv = np.hypot(dx, dy); ep = lambda c: np.hypot(A[c][a], B[c][b]) * k
    ex = th * np.where(no, 40., 3.); sv = np.sqrt(((dx * ep("epmra")) ** 2 + (dy * ep("epmdec")) ** 2) / np.maximum(dv, 1e-9) ** 2 + ex ** 2); M = A["M"][a] + B["M"][b]; vm = 29.785 * np.sqrt(2 * M / s); o = (dv < vm + 2 * sv) & (sv < 1) & (s > SMIN) & (s < SMAX)
    a, b, th = a[o], b[o], th[o]; d = r1[a] - r2[b]; x, y = (d * e2[b]).sum(1), (d * n2[b]).sum(1); h = np.hypot(x, y)
    return dict(id1=A["id"][a], id2=B["id"][b], kind=np.full(len(a), kind, np.int8), shift=np.full(len(a), shift, np.int8), s=s[o].astype("f4"), plx=plx[o].astype("f4"), sv=sv[o].astype("f4"), dv=dv[o].astype("f4"), vm=vm[o].astype("f4"), M=M[o].astype("f4"), MG1=A["MG"][a].astype("f4"), MG2=B["MG"][b].astype("f4"), G1=A["G"][a].astype("f4"), G2=B["G"][b].astype("f4"), dens=B["dens"][b], ra=B["ra"][b], dec=B["dec"][b], sealed_x=(x / h).astype("f4"), sealed_y=(y / h).astype("f4"))


def region(k):
    o = O + k + ".npz"
    if os.path.exists(o): return 0
    F = sorted(glob.glob(D + f"gs/GaiaSource_{k}*.parquet")); d = pd.concat([pd.read_parquet(f) for f in F], ignore_index=True).drop_duplicates("source_id"); d = d[np.isfinite(d.phot_g_mean_mag) & np.isfinite(d.pmra) & np.isfinite(d.bp_rp)]; MG = (d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100)).values; col = d.bp_rp.values
    wd = (MG > 3.25 * col + 9.63) & (d.phot_bp_mean_flux_over_error > 5).values & (d.phot_rp_mean_flux_over_error > 5).values; bad = ~wd & (MG > 2.9 * col + 7.5) & (MG > 5)      # between the sequences: poor colours, not used as living stars
    f = lambda q, m: dict(id=q.source_id.values, ra=q.ra.values, dec=q.dec.values, plx=q.parallax.values, eplx=q.parallax_error.values, pmra=q.pmra.values, pmdec=q.pmdec.values, epmra=q.pmra_error.values, epmdec=q.pmdec_error.values, rv=q.radial_velocity.astype("f8").values, G=q.phot_g_mean_mag.values, MG=MG[m], M=np.full(len(q), .6) if q is W else np.clip(mlr.mass(MG[m]), .08, 1.5))
    W, L = d[wd], d[~wd & ~bad]; A0, B0 = f(W, wd), f(L, ~wd & ~bad); r2, e2, n2 = tri(B0["ra"], B0["dec"]); T = cKDTree(r2); g = np.random.default_rng(0); q = g.choice(len(r2), min(4000, len(r2)), replace=False); dq = T.query(r2[q], 60)[0][:, -1]; B0["dens"] = (np.log10(60 / (np.pi * np.median(dq[cKDTree(r2[q]).query(r2, 5)[1]], 1) ** 2) * (np.pi / 180) ** 2)).astype("f4"); R = []
    near = B0["plx"] > 2; C = {c: v[near] for c, v in B0.items()}; rc, ec, nc = r2[near], e2[near], n2[near]
    for kind, A, B, (rb, eb, nb) in ((0, A0, B0, (r2, e2, n2)), (1, C, C, (rc, ec, nc))):
        if not len(A["id"]): continue
        r1, e1, n1 = tri(A["ra"], A["dec"]); R.append(select(A, B, r1, e1, n1, rb, eb, nb, kind, 0)); m = np.ones(len(r1), bool) if kind == 0 else A["id"] % 4 == 0; A_ = {c: v[m] for c, v in A.items()}
        for z in range(8):
            t = np.radians(45 * z); w = np.radians(1.5); x = r1[m] * np.cos(w) + (e1[m] * np.sin(t) + n1[m] * np.cos(t)) * np.sin(w); x /= np.linalg.norm(x, axis=1)[:, None]; ra = np.degrees(np.arctan2(x[:, 1], x[:, 0])); de = np.degrees(np.arcsin(x[:, 2])); _, e_, n_ = tri(ra, de); R.append(select(A_, B, x, e_, n_, rb, eb, nb, kind, z + 1))
    c = {x: np.concatenate([r[x] for r in R]) for x in R[0]}; np.savez(o[:-4] + "_tmp.npz", nwd=len(W), nl=len(L), **c); os.replace(o[:-4] + "_tmp.npz", o); return k, len(W), len(L), [int(((c["kind"] == a) & (c["shift"] == 0)).sum()) for a in (0, 1)], [int(((c["kind"] == a) & (c["shift"] > 0)).sum()) for a in (0, 1)]


if __name__ == "__main__":
    os.makedirs(O, exist_ok=True); t = time.time(); L = sys.argv[2:] or sorted({os.path.basename(f)[11:14] for f in glob.glob(D + "gs/GaiaSource_*.parquet")}); print(len(L), "regions", flush=True)
    with Pool(int(sys.argv[1]), maxtasksperchild=4) as p:
        for i, r in enumerate(p.imap_unordered(region, L)): print(i + 1, r, "%.0fs" % (time.time() - t), flush=True)
