"""Write the tables of nodes/globular-clusters-lack-wide-binaries"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, nbmask as N, gctab as gt
O = "nodes/globular-clusters-lack-wide-binaries/"; c, f = C.load(); t = gt.load().set_index("name"); s0 = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "zplx"]).set_index("source_id")
c["lrhoh"] = c.cluster.map(t.lrhoh); d = pd.concat([c, f], ignore_index=True); K = ["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp", "rrh", "sig0", "lrhoh", "vt", "n", "T7", "To", "P", "a", "A", "acc", "s2", "det"]
R = {"D": 3, "phot_g_mean_mag": 3, "bp_rp": 3, "rrh": 3, "vt": 1, "T7": 2, "To": 2, "P": 4, "a": 4, "A": 4, "acc": 4, "s2": 3}
S = d[d.kind == "data"][K].round(R); S["det"] = S.det.astype(int); S["flips"] = S.source_id.map(d[d.kind == "flip"].groupby("source_id").size()).fillna(0).astype(int); S["flips_det"] = S.source_id.map(d[d.kind == "flip"].groupby("source_id").det.sum()).fillna(0).astype(int); S["inj"] = S.source_id.map(d[d.kind == "inj"].groupby("source_id").size()).fillna(0).astype(int)
S.sort_values(["cluster", "source_id"]).to_csv(O + "stars.csv.gz", index=False)
I = d[(d.kind == "inj") & d.det][["source_id", "iP", "iM2", "ie", "ici", "T7", "To", "P", "A", "s2"]].round(4); I.to_csv(O + "injections_recovered.csv.gz", index=False)
B = []
for i, cl in zip(S.source_id, S.cluster):
    if cl == "FIELD": continue
    nb = N.neigh(cl, i)
    if nb is not None: B += [(i, x, y, g) for x, y, g in zip(*nb) if g < 5 and np.hypot(x, y) < 2.1]
pd.DataFrame(B, columns=["source_id", "dx_arcsec", "dy_arcsec", "dG"]).round(4).to_csv(O + "neighbours.csv.gz", index=False); D = S[S.det == 1].drop(columns=["flips", "flips_det", "inj"]); D.to_csv(O + "binaries.csv", index=False); print(len(S), len(I), len(B), len(D), D.cluster.ne("FIELD").sum())
