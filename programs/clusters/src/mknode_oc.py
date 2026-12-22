"""Tables of nodes/open-clusters-keep-their-star-pairs"""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocrate as R, ocstep as S, ocphys as P, b1read as B1, wideana as W, compare as C, nbmask as N, ocfit as Q; O = "nodes/open-clusters-keep-their-star-pairs/"
s, d = R.load(); x = d[d.kind == "data"].drop_duplicates("source_id").set_index("source_id")[["T7", "To", "P", "A", "s2"]]; m = R.tab(s, d); del d; o, g, rf = S.tables(); m = m[m.cls.isin(["dwarf", "giant"])]; m = m.merge(o[["ID", "cls"]], on=["ID", "cls"]).join(x, on="source_id")
m["area"] = 0; t = m[["source_id", "ID", "cls", "role", "g", "plx", "k", "b", "e", "keep", "T7", "To", "P", "A", "s2"]].rename(columns=dict(k="det", b="false", e="exposure", keep="stay")).round(dict(g=2, plx=4, false=3, exposure=4, stay=3, T7=1, To=1, P=3, A=3, s2=2)); t["cls"] = t.cls.str[0]; t.sort_values(["ID", "cls", "role"]).to_csv(O + "open_stars.csv.gz", index=False)
o["cls"] = o.cls.str[0]; o[["ID", "name", "cls", "n", "nf", "fc", "age", "dist", "mass", "mini", "rho", "vesc", "trh"]].rename(columns=dict(n="members", nf="field", fc="contamination", age="age_gyr", dist="dist_pc", mini="initial_mass", rho="density", trh="relaxation_myr")).round(dict(contamination=4, age_gyr=4, dist_pc=0, mass=1, initial_mass=1, density=4, vesc=3, relaxation_myr=2)).to_csv(O + "open_clusters.csv", index=False)
c = W.load(); c = c[c.pmok & ~c.rvbad & (c.bp_rp > .8) & (c.cluster != "2MASS-GC01")]; I = c[c.kind == "inj"]; n = I.groupby("source_id").size(); i = I[I.det].groupby("source_id").size(); f = c[c.kind == "flip"].groupby("source_id").det.agg(["sum", "size"]); q = c[c.kind == "data"][["source_id", "cluster", "D", "phot_g_mean_mag", "bp_rp", "rrh", "det", "T7", "To", "P", "A", "s2"]].copy(); q["det"] = q.det.astype(int)
q["inj"] = q.source_id.map(n).fillna(0).astype(int); q["inj_found"] = q.source_id.map(i).fillna(0).astype(int); q["flips"] = q.source_id.map(f["size"]).fillna(0).astype(int); q["flips_det"] = q.source_id.map(f["sum"]).fillna(0).astype(int); q = q[q.cluster.isin(g.name)]; q.round(dict(D=3, phot_g_mean_mag=2, bp_rp=3, rrh=2, T7=1, To=1, P=3, A=3, s2=2)).to_csv(O + "globular_stars.csv.gz", index=False)
g[["name", "n", "kc", "dist", "mass", "mini", "rho", "vesc", "trh"]].rename(columns=dict(n="stars", kc="pairs", dist="dist_pc", mini="initial_mass", rho="density", trh="relaxation_myr")).round(dict(dist_pc=0, density=2, vesc=2, relaxation_myr=0)).to_csv(O + "globular_clusters.csv", index=False)
F = pd.read_parquet("data/clusters/fieldall.parquet"); r = C.rate(F[F.vphi < 0]); pd.DataFrame([dict(pairs=r[0], stars=r[1], exposure=round(r[2], 1), false=round(r[3], 2))]).to_csv(O + "halo_field.csv", index=False)
T = dict(X=np.geomspace(1e11, 1e15, 81))
for run, v in (("s10_young_22", 10), ("s20_young_23", 20), ("s40_young_24", 40)): a, _ = B1.read(glob.glob(f"data/clusters/b1/{run}*.parquet")[0], T["X"]); k = 1 / a[:, 0]; T[f"left_{v}kms"] = np.round(k / k[0], 4)
pd.DataFrame(T).to_csv(O + "survival.csv", index=False)
L = []
for cl in ("NGC_6838", "NGC_6121"):
    for a in q[q.cluster == cl].source_id:
        b = N.neigh(cl, a)
        if b is not None and len(b[0]): L.append(pd.DataFrame(dict(source_id=a, dx_arcsec=np.round(b[0], 3), dy_arcsec=np.round(b[1], 3), dG=np.round(b[2], 2))))
pd.concat(L).to_csv(O + "neighbours.csv.gz", index=False); print(len(t), len(o), len(q), q.det.sum(), len(L), rf)
import ocmil, contextlib, io
y = pd.read_csv("data/clusters/oc/cg20.tsv", sep="\t", comment="#").iloc[2:]; y.columns = [v.strip() for v in y.columns]; ag = pd.Series(10 ** (pd.to_numeric(y.AgeNN, errors="coerce").values - 9), index=y.Cluster.str.strip().values); ag = ag[~ag.index.duplicated()]
z = pd.read_csv(O + "open_clusters.csv"); z["age_cg2020"] = z.name.map(ag).round(2); z.to_csv(O + "open_clusters.csv", index=False)
import gctab as gt; k = ocmil.read(); t = gt.load().set_index("name"); k["birth_mass"] = (10 ** t.lMini.reindex(k.index)).round(0); k["young"] = k.index.isin(["Pal_1", "Pal_12", "Ter_7", "Arp_2"]).astype(int); k = k[["mid", "emid", "all", "eall", "birth_mass", "young"]].rename(columns=dict(mid="f_core_to_half_mass", emid="e1", all="f_whole_field", eall="e2")); k.index.name = "name"; k.to_csv(O + "photometric_fractions.csv")
sys.argv = ["strate.py", "expected"]
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/clusters/src/strate.py").read())
v = pd.concat([st.assign(set=st.grp), ctl.assign(set="halo dwarfs")]); v["exposure"] = v.e.fillna(ctl.e.mean()); v["false"] = v.b.fillna(0); v = v.reset_index()[["source_id", "set", "name", "g", "D", "evolved", "k", "exposure", "false", "T7", "To", "P", "A", "s2"]].rename(columns=dict(k="det")); v["evolved"] = (v.evolved == True).astype(int); v.round(dict(g=2, D=3, exposure=4, T7=1, To=1, P=3, A=3, s2=2)).to_csv(O + "stream_stars.csv.gz", index=False); print(v.groupby("set").det.agg(["size", "sum"]))
