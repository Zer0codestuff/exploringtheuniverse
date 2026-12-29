"""Round 11, POST HOC: member lists of others (Kos 2024; Jerabkova 2021 Hyades; Roeser & Schilbach 2019 Hyades and Praesepe) checked with DR4 speeds. For list stars 50 to 200 pc from the centre: does the speed along the line of sight fit the cluster's motion? Leading and trailing tail apart."""
import sys, io; sys.path[:0] = ["programs/clusters/src", "."]; import occ, ocsky as S, ocnb as B, numpy as np, pandas as pd; L = "data/clusters/r12/lists/"
def tsv(f): t = [l for l in open(f) if not l.startswith("#") and l.strip()]; d = pd.read_csv(io.StringIO("".join([t[0]] + t[3:])), sep="\t", low_memory=False); d.columns = [c.strip() for c in d.columns]; return d
d = pd.read_parquet("data/clusters/r12/cat.parquet", columns="source_id x y z vx vy vz ux uy uz dist G MG radial_velocity radial_velocity_error double".split()); d = d[d.radial_velocity_error < 8].reset_index(drop=True); J = np.argsort(d.source_id.values); I = d.source_id.values[J]
def run(name, n, ids, extra=""):
    ids = pd.to_numeric(pd.Series(ids), errors="coerce").dropna().astype("int64").unique(); p = np.clip(np.searchsorted(I, ids), 0, len(I) - 1); q = d.iloc[J[p[I[p] == ids]]]; c, v, _ = occ.center(d, n); A = occ.axes(c, v); T = occ.tube(n, "newton", "c"); X = (q[["x", "y", "z"]].values - c) @ A.T; R = np.linalg.norm(X, axis=1); y = np.clip(X[:, 1], -330, 330); t = T["H"](y) @ T["W"]; V = (t[:, 2:]) @ A + v; u = q[["ux", "uy", "uz"]].values; dr = ((q[["vx", "vy", "vz"]].values - V) * u).sum(1); e = np.hypot(q.radial_velocity_error.values, 1.); ok = np.abs(dr) < 3 * e; far = np.abs(dr) > np.maximum(3 * e, 10); w = (R > 50) & (R < 200); o = []
    for s in (1, -1): k = w & (X[:, 1] * s > 0); o.append((k.sum(), (k & ok).sum()))
    core = R < 10; (a, b), (a2, b2) = o; r = lambda x, z: "%.2f+-%.2f" % (x / z, x / z * np.sqrt(1 / x + 1 / z)) if x and z else "-"
    print("%-11s %-13s stars %5d with speed %4d | core fits %3d/%3d | lead %3d of %3d fit (%.2f), trail %3d of %3d (%.2f) | ratio list %s, proven %s %s" % (name, n, len(ids), len(q), (core & ok).sum(), core.sum(), b, a, b / max(a, 1), b2, a2, b2 / max(a2, 1), r(a, a2), r(b, b2), extra), flush=True); return [a, b, a2, b2]
Z = {}
for n in S.NAMES:
    f = L + "kos_%s.tsv" % B.CL[n][0]
    try: t = tsv(f)
    except Exception as e: print("Kos", n, "missing", str(e)[:60]); continue
    pc = [c for c in t.columns if c.lower().startswith(("pmemb", "prob", "memb"))]; P = pd.to_numeric(t[pc[0]], errors="coerce") if pc else None; k = P > .5 if pc else slice(None); Z[n] = run("Kos p>0.5", n, t.GaiaDR3[k], str(pc[:2]))
run("Jerabkova", "Hyades", tsv(L + "jera.tsv").GaiaEDR3); run("Roeser", "Hyades", tsv(L + "roeh.tsv").Source); run("Roeser", "Praesepe", tsv(L + "roep.tsv").Source)
a = np.array(list(Z.values())); print("Kos, all: list %d/%d, proven %d/%d" % (a[:, 0].sum(), a[:, 2].sum(), a[:, 1].sum(), a[:, 3].sum()))
