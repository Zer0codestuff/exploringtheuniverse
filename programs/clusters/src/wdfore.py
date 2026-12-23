"""Round 8, goal 2, forecast: how many cluster orbits have a companion too heavy for its light (white dwarf), how many false ones to expect. No mass against age is printed."""
import glob, os, sys, requests, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import align as Q
R = "data/clusters/r8/"; f = R + "members_mass.tsv"
if not os.path.exists(f):
    r = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/686/A42/members&-out.max=unlimited&-out=ID,GaiaDR3,Prob,Gmag,BP-RP,Mass50", timeout=600); r.raise_for_status(); open(f, "wb").write(r.content)
m = pd.read_csv(f, sep="\t", comment="#", dtype=str).iloc[2:].apply(lambda x: x.str.strip()); print("members", len(m)); m = pd.DataFrame(dict(ID=m.ID.astype(int), source_id=m.GaiaDR3.astype("int64"), Prob=m.Prob.astype(float), Gm=pd.to_numeric(m.Gmag, errors="coerce"), col=pd.to_numeric(m["BP-RP"], errors="coerce"), M1=pd.to_numeric(m.Mass50, errors="coerce")))
c = pd.read_parquet("data/clusters/oc/clusters.parquet"); c = c[c.Type.isin(["o", "m"])][["ID", "Name", "dist50", "logAge50", "Plx"]]; m = m[m.Prob > .5].merge(c, on="ID").sort_values("Prob", ascending=False).drop_duplicates("source_id"); m.to_parquet(R + "wdmem.parquet")
o = pd.concat([pd.read_parquet(x) for x in glob.glob(R + "nss2/*.parquet")], ignore_index=True); print("columns", list(o.columns)); o = Q.one(o[o.solution_type.isin(["Orbital", "OrbitalAlternative", "AstroSpectroSB1"]) & o.semi_major_axis.notna()]); o.to_parquet(R + "orb_a.parquet"); print("orbits with a size", len(o))
# limits: main-sequence binary and hierarchical triple, light ~ M^4.5 (G band, 0.5 to 2 Msun)
def A(q, S): return q / (1 + q)**(2 / 3) * (1 - S * (1 + q) / (q * (1 + S)))
k = np.linspace(.02, 1, 999); print("largest A: two stars %.3f, triple %.3f" % (A(k, k**4.5).max(), A(2 * k, 2 * k**4.5).max()))
x = m.merge(o, on="source_id", suffixes=("", "_o")); x["A"] = x.semi_major_axis / x.Plx * x.M1**(-1 / 3) * (x.period / 365.25)**(-2 / 3); x["eA"] = x.A * np.hypot(x.semi_major_axis_error / x.semi_major_axis, .03); x.to_parquet(R + "wdcand.parquet"); print("member orbits", len(x), "with M1", x.M1.notna().sum())
At = A(2 * k, 2 * k**4.5).max(); As = A(k, k**4.5).max(); x = x[x.M1.notna() & (x.semi_major_axis_error < .1 * x.semi_major_axis)]
for l, a in (("above two stars", As), ("above triple", At)):
    w = x[x.A - 2 * x.eA > a]; g = pd.cut(w.logAge50, [0, 7.6, 8, 8.5, 9, 11]); t = pd.cut(x.logAge50, [0, 7.6, 8, 8.5, 9, 11]); print(l, len(w), "clusters", w.ID.nunique(), "| by log age (<7.6, 8, 8.5, 9, >9):", g.value_counts(sort=False).tolist(), "of", t.value_counts(sort=False).tolist(), "| expected false members", round((1 - w.Prob).sum(), 1))
