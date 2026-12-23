"""Round 8: are binary orbits inside open clusters aligned with each other? Rule frozen in LOG.md 12-23 11:30.
align.py prep: matched field orbits for every member. align.py null: fake sets and injections only. align.py open: real members."""
import sys, numpy as np, pandas as pd
from scipy.spatial import cKDTree
R = "data/clusters/r8/"; O = "data/clusters/oc/"; D = np.pi / 180; KM = 300; K = 60; rng = np.random.default_rng(8)
def quant(i, n):
    i, n = i * D, n * D; s = np.sin(i)**2
    return np.stack([np.cos(i)**2, s * np.cos(2 * n), s * np.sin(2 * n), np.cos(i)], -1)
def one(d):
    """one row per star: 79,185 stars also have an OrbitalAlternative row (found after the first opening, LOG.md 12-23 12:15)"""
    return d.assign(alt=d.solution_type == "OrbitalAlternative").sort_values(["alt", "source_id"], kind="stable").drop_duplicates("source_id").sort_values("source_id").drop(columns="alt").reset_index(drop=True)
def prep(cut=20, name="align.npz"):
    d = pd.read_parquet(R + "orb.parquet"); d = d[(d.inclination_error < cut) & (d.pos_ascending_node_error < cut) & (d.period > 0) & (d.significance > 0)]; d = one(d)
    c = pd.read_parquet(O + "clusters.parquet"); c = c[c.Type.isin(["o", "m"])]; a = pd.read_parquet(O + "members.parquet"); m = a[(a.Prob > .5) & a.ID.isin(c.ID)].sort_values("Prob", ascending=False).drop_duplicates("GaiaDR3")
    import glob; g = pd.concat([pd.read_parquet(x) for x in [R + "gmag/all.parquet"]]).set_index("source_id").phot_g_mean_mag
    d["G"] = g.reindex(d.source_id).values; print("orbits", len(d), "without G", int(d.G.isna().sum())); d = d[d.G.notna()].reset_index(drop=True)
    r, e = d.ra.values * D, d.dec.values * D; X = np.c_[np.cos(e) * np.cos(r), np.cos(e) * np.sin(r), np.sin(e)]
    F = np.c_[X / (3 * D), d.G / .5, np.log10(d.period) / .1, np.log10(d.significance) / .15]; f = ~d.source_id.isin(a.GaiaDR3).values; fi = np.flatnonzero(f); t = cKDTree(F[f])
    assert d.source_id.is_unique; x = m[["ID", "GaiaDR3"]].merge(d.reset_index()[["index", "source_id"]], left_on="GaiaDR3", right_on="source_id"); q, j = t.query(F[x["index"].values], KM, workers=3)
    sep = np.degrees(np.arccos(np.clip((X[x["index"].values][:, None] * X[fi[j[:, :K]]]).sum(-1), -1, 1))); print("members with orbit", len(x), "clusters", x.ID.nunique(), "field separation median, 95 percent [deg]", np.percentile(sep, [50, 95]).round(2), "match distance", np.percentile(q[:, K - 1], [50, 95]).round(2))
    A = quant(d.inclination.values, d.pos_ascending_node.values); np.savez(R + name, ID=x.ID.values, sid=x.GaiaDR3.values, mem=A[x["index"].values], fld=A[fi[j]].astype("f4"), P=d.period.values[x["index"].values], G=d.G.values[x["index"].values], ty=d.solution_type.values[x["index"].values].astype("U20"))
class S:
    def __init__(s, k=K, sel=None, name="align.npz"):
        z = np.load(R + name); w = np.ones(len(z["ID"]), bool) if sel is None else sel(z); s.ID, s.c = np.unique(z["ID"][w], return_inverse=True); s.f = z["fld"][w].astype(float); s.mu = s.f[:, :k].mean(1); s.sd = (s.f[:, :k] - s.mu[:, None]).std((0, 1)); s.k = k; s.mem = z["mem"][w]; s.n = np.bincount(s.c); s.pairs = (s.n * (s.n - 1) / 2).sum(); s.N = len(s.c); s.a = np.arange(s.N)
    def stat(s, q):
        u = (q - s.mu) / s.sd; M = np.stack([np.bincount(s.c, u[:, k]) for k in range(4)], 1); V = np.stack([np.bincount(s.c, u[:, k]**2) for k in range(4)], 1); p = (M**2 - V) / 2; t = p[:, :3].sum(1); r = s.n >= 10
        z = t[r] / np.sqrt(3 * s.n[r] * (s.n[r] - 1) / 2); return t.sum() / s.pairs, z.max() if len(z) else 0, p[:, 3].sum() / s.pairs, z
    def fake(s): return s.f[s.a, rng.integers(0, s.k, s.N)]
    def inject(s, f):
        ax = rng.normal(size=(len(s.n), 3)); ax /= np.linalg.norm(ax, axis=1)[:, None]; i = np.degrees(np.arccos(ax[:, 2])); n = np.degrees(np.arctan2(ax[:, 1], ax[:, 0])); t = quant(i, n)[s.c]; q = s.fake(); b = ((s.f - t[:, None])**2).sum(-1).argmin(1); h = rng.random(s.N) < f; q[h] = s.f[s.a, b][h]; return q
def null():
    s = S(); print("members %d, clusters with a pair %d, pairs %d, clusters with 10+ %d" % (s.N, (s.n > 1).sum(), s.pairs, (s.n >= 10).sum())); T = np.array([s.stat(s.fake())[:3] for _ in range(10000)]); np.save(R + "align_null.npy", T); th = np.quantile(T, 1 - .01 / 3, axis=0)
    print("fake sets mean", T.mean(0).round(5), "sd", T.std(0).round(5), "limit p = 0.0033", th.round(4))
    for f in (.05, .1, .15, .2, .3, .5, .7):
        J = np.array([s.stat(s.inject(f))[:3] for _ in range(200)]); print("share %.2f: A %.4f +- %.4f, B %.2f, C %.4f | found A %.2f B %.2f C %.2f" % (f, J[:, 0].mean(), J[:, 0].std(), J[:, 1].mean(), J[:, 2].mean(), *(J > th).mean(0)), flush=True)
if __name__ == "__main__": dict(prep=prep, null=null)[sys.argv[1]]()
