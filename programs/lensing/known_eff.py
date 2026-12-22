"""Fate of the DR4 microlensing-table events with G < 16 in channel A: at which step of the chain does each one drop out? A test of the efficiency on real events."""
import os, sys, glob, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, cuts_a
V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet"); V["sn"] = V.paczynski3_einstein_radius / V.paczynski3_einstein_radius_error; V["te"] = V.paczynski2_te.fillna(V.paczynski1_te); ids = set(V.source_id)
S = []
for f in glob.glob(store.OUT + "/stat/*.parquet"):
    s = pd.read_parquet(f.replace("/stat/", "/src/"), columns=["source_id"]).source_id.values; i = np.where(np.isin(s, V.source_id.values))[0]
    if len(i): t = pd.read_parquet(f).iloc[i].copy(); t["source_id"] = s[i]; S.append(t)
S = pd.concat(S, ignore_index=True); J, _ = cuts_a.load(); 
if "source_id" not in J: print(J.columns.tolist())
J = J[J.source_id.isin(ids)]; J["t1"] = cuts_a.tier1(cuts_a.feats(J, "p")); F = pd.read_parquet(R + "/data/lensing/final_a_real.parquet"); ok = set(F[F.ok].source_id) if F.ok.any() else set(F.source_id)
d = V[["source_id", "paczynski0_g0", "sn", "paczynski3_einstein_radius", "paczynski3_chi2_dof", "te", "paczynski2_u0", "paczynski2_tmax"]].merge(S, on="source_id"); d["joint"] = d.source_id.isin(J.source_id); d["tier1"] = d.source_id.isin(J[J.t1].source_id); d["final"] = d.source_id.isin(ok)
d.to_parquet(R + "/data/lensing/known_eff.parquet"); print("in the store", len(d))
for a, b in ((-99, 3), (3, 5), (5, 10), (10, 999)): x = d[(d.sn >= a) & (d.sn < b)]; print("DPAC theta_E S/N %d to %d: n %d, joint %d, tier1 %d, final %d" % (a, b, len(x), x.joint.sum(), x.tier1.sum(), x.final.sum()))
x = d[d.sn > 5].sort_values("sn"); f = cuts_a.feats(J.set_index("source_id"), "p"); C = cuts_a.C; print(C); print(x[["source_id", "paczynski0_g0", "sn", "paczynski3_einstein_radius", "te", "nt", "c5", "c9", "joint", "tier1", "final"]].round(2).to_string()); print(f[f.index.isin(x.source_id)].round(2).to_string())
