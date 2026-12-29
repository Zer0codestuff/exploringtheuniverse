"""Round 11, before the freeze: share of stars with a usable DR4 speed along each tail. Sky pixels (0.9 degrees) at the places of 10 model stars per tail (50 to 200 pc), ALL stars at that distance (no motion used, so no member is counted). From the bulk files; the archive was overloaded."""
import sys, os, inspect; sys.path[:0] = ["nodes/star-stream-gd1-calm-sideways", "programs/clusters/src"]; import bulk, ocsky as S, healpy as hp, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
exec(inspect.getsource(bulk.table).replace("def table", "def groups").replace("return d if ids is None else d[np.isin(d.source_id.values, ids)]", "return d"), bulk.__dict__)
O = "data/clusters/r12/comp/"; os.makedirs(O, exist_ok=True); NSS = pd.read_parquet("data/clusters/r12/nss.parquet", columns=["source_id"]).source_id.values; C = "source_id phot_g_mean_mag parallax radial_velocity_error".split(); W = []; LV = 6; SH = 59 - 2 * LV
for n in S.NAMES:
    T, P, D, ra, de, M = S.stars(n); R = np.linalg.norm(P[:, :3], axis=1)
    for s, nm in ((1, "lead"), (-1, "trail")):
        k = np.flatnonzero((R > 50) & (R < 200) & (P[:, 1] * s > 0)); k = k[np.argsort(R[k])][(np.linspace(.05, .95, 10) * len(k)).astype(int)]
        for i in k: W.append((n, nm, hp.ang2pix(2**LV, ra[i], de[i], nest=True, lonlat=True), R[i], D[i]))
W = pd.DataFrame(W, columns="n nm pix R D".split()); px = np.unique(W.pix.values); L = [z for z in bulk.files("GaiaSource/") if "region" in z[0]]; J = []
for z in L:
    a, b = bulk.region(z[0]); q = px[((px + 1) << SH > a) & (px << SH <= b)]
    if len(q): J.append((z, q))
print("pixels", len(px), "files", len(J), flush=True)
def get(j):
    (f, n), q = j; ids = np.sort(np.concatenate([(p << SH) + np.arange(0, 1 << SH, 1 << (SH - 7)) for p in q])); d = bulk.groups(f, n, C, ids)
    if d is None: return None
    p = d.source_id.values.astype("int64") >> SH; d["pix"] = p; return d[np.isin(p, q) & (d.phot_g_mean_mag < 15.6).values]
with ThreadPoolExecutor(8) as ex: A = pd.concat([d for d in ex.map(get, J) if d is not None], ignore_index=True).rename(columns=dict(phot_g_mean_mag="gmag", radial_velocity_error="erv"))
A.to_parquet(O + "all.parquet"); print("stars", len(A), flush=True)
for (n, nm), w in W.groupby(["n", "nm"], sort=False):
    d = pd.concat([(lambda z: z[z.parallax.isna() | z.parallax.between(1000 / r.D / 1.35, 1000 / r.D / .7)])(A[A.pix == r.pix]).assign(R=r.R, D=r.D) for r in w.itertuples()]); d.to_parquet(O + "%s_%s.parquet" % (n, nm)); d = d.drop_duplicates("source_id"); nul = d.parallax.isna(); o = []
    for a, b in ((8, 11), (11, 13), (13, 14), (14, 14.5), (14.5, 15), (15, 15.5)): z = d[(d.gmag > a) & (d.gmag < b) & ~nul]; o.append("%g-%g n%d %.2f %.2f %.2f" % (a, b, len(z), z.erv.notna().mean(), (z.erv < 5).mean(), (z.erv < 8).mean()))
    m = d.gmag < 15; print("%-12s %-5s stars %d, no parallax %d, of them with an nss parallax nearer than 625 pc %.2f | speed, <5, <8 km/s: %s" % (n, nm, len(d), nul.sum(), np.isin(d.source_id[nul & m].values, NSS).mean(), "; ".join(o)), flush=True)
