"""Round 8: attacks on the pair correlation. alignkill.py split | fake"""
import sys, glob; sys.path.insert(0, "programs/clusters/src"); import numpy as np, pandas as pd, align as Q
from scipy.spatial import cKDTree
R, O, D = Q.R, Q.O, Q.D
n = pd.read_parquet(O + "clusters.parquet").set_index("ID")
def line(l, s, m=400):
    A, B, C, _ = s.stat(s.mem); T = np.array([s.stat(s.fake())[:3] for _ in range(m)]); print("%-34s orbits %5d pairs %6d A %7.4f (%4.1f s) C %7.4f (%4.1f s)" % (l, s.N, s.pairs, A, A / T[:, 0].std(), C, C / T[:, 2].std()), flush=True)
def split():
    z0 = np.load(R + "align.npz"); d = n.dist50; ID = z0["ID"]; ag = n.logAge50; P, G = np.median(z0["P"]), np.median(z0["G"]); di = d.reindex(ID).values; a = ag.reindex(ID).values; b = n.GLON.reindex(ID).values; N = pd.Series(ID).map(pd.Series(ID).value_counts()).values
    for l, w in [("all", ID == ID), ("period short", z0["P"] < P), ("period long", z0["P"] >= P), ("bright", z0["G"] < G), ("faint", z0["G"] >= G)] + [("distance %d to %d pc" % (u, v), (di >= u) & (di < v)) for u, v in ((0, 200), (200, 500), (500, 1000), (1000, 9999))] + [("age %.1f to %.1f" % (u, v), (a >= u) & (a < v)) for u, v in ((0, 7.5), (7.5, 8.3), (8.3, 9), (9, 11))] + [("l %d to %d" % (u, u + 90), (b % 360 >= u) & (b % 360 < u + 90)) for u in (0, 90, 180, 270)] + [("size 2 to 5", N <= 5), ("size 6 to 15", (N > 5) & (N <= 15)), ("size 16+", N > 15), ("open (o)", (n.Type.reindex(ID) == "o").values), ("moving group (m)", (n.Type.reindex(ID) == "m").values)]: line(l, Q.S(sel=lambda z: w))
    for k in (20, 150, 300): line("field matches %d" % k, Q.S(k=k), 200)
    s = Q.S(); u = (s.mem - s.mu) / s.sd; v = []
    for c in range(len(s.n)):
        i = np.flatnonzero(s.c == c)
        if len(i) > 1: q = u[i]; M = q.sum(0); p = (M**2 - (q**2).sum(0)) / 2; v.append((n.Name[s.ID[c]], len(i), p[:3].sum(), p[3], n.dist50[s.ID[c]], n.logAge50[s.ID[c]]))
    v = pd.DataFrame(v, columns="name n A C dist logAge".split()); print("sum A %.0f C %.0f" % (v.A.sum(), v.C.sum())); print(v.sort_values("A", ascending=False).head(8).round(1).to_string()); print(v.sort_values("C", ascending=False).head(8).round(1).to_string()); print("without the 5 largest: A %.0f C %.0f" % (np.sort(v.A)[:-5].sum(), np.sort(v.C)[:-5].sum()))
    # pairs: separation on the sky and period ratio
    d = pd.read_parquet(R + "orb.parquet", columns=["source_id", "ra", "dec"]).drop_duplicates("source_id").set_index("source_id").reindex(np.load(R + "align.npz")["sid"]); r, e = d.ra.values * D, d.dec.values * D; X = np.c_[np.cos(e) * np.cos(r), np.cos(e) * np.sin(r), np.sin(e)]; I, J = [], []
    for c in range(len(s.n)): i = np.flatnonzero(s.c == c); x, y = np.triu_indices(len(i), 1); I.append(i[x]); J.append(i[y])
    I, J = np.concatenate(I), np.concatenate(J); th = np.degrees(2 * np.arcsin(np.linalg.norm(X[I] - X[J], axis=1) / 2)); lp = np.abs(np.log10(z0["P"][I] / z0["P"][J])); a = (u[I, :3] * u[J, :3]).sum(1); c = u[I, 3] * u[J, 3]
    for l, q, E in (("separation [deg]", th, [0, .01, .05, .2, .5, 1, 2, 5, 90]), ("log period ratio", lp, [0, .01, .03, .1, .3, 1, 4])):
        for x, y in zip(E, E[1:]): w = (q >= x) & (q < y); print("%s %.2f to %.2f: pairs %d A %.4f +- %.4f C %.4f +- %.4f" % (l, x, y, w.sum(), a[w].mean(), a[w].std() / w.sum()**.5, c[w].mean(), c[w].std() / w.sum()**.5))
def fake(nset=60, scale=.4):
    d = pd.read_parquet(R + "orb.parquet"); d = d[(d.inclination_error < 20) & (d.pos_ascending_node_error < 20) & (d.period > 0) & (d.significance > 0)]; d = Q.one(d); d["G"] = pd.read_parquet(R + "gmag/all.parquet").set_index("source_id").phot_g_mean_mag.reindex(d.source_id).values; d = d[d.G.notna()].reset_index(drop=True)
    z0 = np.load(R + "align.npz"); al = pd.read_parquet(O + "members.parquet", columns=["GaiaDR3"]).GaiaDR3; r, e = d.ra.values * D, d.dec.values * D; X = np.c_[np.cos(e) * np.cos(r), np.cos(e) * np.sin(r), np.sin(e)]; H = np.c_[d.G / .5, np.log10(d.period) / .1, np.log10(d.significance) / .15]; A = Q.quant(d.inclination.values, d.pos_ascending_node.values)
    fi = np.flatnonzero(~d.source_id.isin(al).values); t = cKDTree(np.c_[X[fi] / (3 * D), H[fi]]); m = pd.Series(d.index, d.source_id)[z0["sid"]].values; u, c = np.unique(z0["ID"], return_inverse=True); rng = np.random.default_rng(18); sd = Q.S().sd; cl = np.bincount(c); pairs = (cl * (cl - 1) / 2).sum(); wt = np.r_[1, .3, .3, .3]
    t2 = cKDTree(np.c_[X[fi] / (scale * D), H[fi] * .3]); s0 = Q.S(); RA, _, RC, _ = s0.stat(s0.mem); out = []
    for k in range(nset):
        # one rotation per cluster: axis perpendicular to the cluster centre, 3 to 8 deg
        cen = np.stack([np.bincount(c, X[m][:, j]) for j in range(3)], 1); cen /= np.linalg.norm(cen, axis=1)[:, None]; v = np.cross(cen, rng.normal(size=cen.shape)); v /= np.linalg.norm(v, axis=1)[:, None]; an = rng.uniform(3, 8, len(cen)) * D
        x, w, a = X[m], v[c], an[c][:, None]; x = x * np.cos(a) + np.cross(w, x) * np.sin(a) + w * (w * x).sum(1)[:, None] * (1 - np.cos(a)); _, j = t2.query(np.c_[x / (scale * D), H[m] * .3], 40, workers=3); u0 = set(); g = np.empty(len(m), int)
        for i in range(len(m)): b = next(b for b in j[i] if b not in u0); u0.add(b); g[i] = fi[b]
        _, q = t.query(np.c_[X[g] / (3 * D), H[g]], Q.K + 1, workers=3); U = (A[g] - A[fi[q[:, 1:]]].mean(1)) / sd; M = np.stack([np.bincount(c, U[:, i]) for i in range(4)], 1); V = np.stack([np.bincount(c, U[:, i]**2) for i in range(4)], 1); p = ((M**2 - V) / 2).sum(0) / pairs; out.append((p[:3].sum(), p[3], *U.mean(0), len(np.unique(g)) / len(g), np.degrees(np.median(np.linalg.norm(X[g] - x, axis=1)))))
        if k % 10 == 9: o = np.array(out); print(k + 1, "compact fakes: A %.4f +- %.4f C %.4f +- %.4f" % (o[:, 0].mean(), o[:, 0].std(), o[:, 1].mean(), o[:, 1].std()), "sets above the real A, C:", (o[:, 0] >= RA).sum(), (o[:, 1] >= RC).sum(), "distinct %.2f shift %.2f deg" % (o[:, 6].mean(), o[:, 7].mean()), flush=True)
    np.save(R + "align_compact.npy", np.array(out))
if __name__ == "__main__": dict(split=split, fake=fake)[sys.argv[1]]()
