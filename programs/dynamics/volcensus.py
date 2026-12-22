"""Joint RV + astrometry census of the 100 pc sample: every star whose best orbit has A > 0.3, jitter < 0.5 mas and P > 3 yr. Output vol/census_joint.parquet"""
import sys, glob, os, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import joint_run as JR, mlr
q = pd.concat([pd.read_parquet(f) for f in glob.glob("data/dynamics/bhw/vol_fit_*.parquet")]).drop_duplicates("source_id"); q = q[(q.A > float(sys.argv[1])) & (q.jit < .5) & (q.n >= 40)]
if not (q.source_id == 6706374111666408960).any() and "ctl" in sys.argv: q = pd.concat([q, pd.DataFrame([dict(source_id=6706374111666408960, G=8.4, plx=12.98, plxo=12.98)])])
L = [(int(r.source_id), r.plxo, float(mlr.mass(np.clip(r.G + 5 * np.log10(r.plxo / 100), 1, 16)))) for r in q.itertuples()]; print(len(L)); r = JR.run(L, "data/dynamics/vol/rv.parquet", "data/dynamics/vol/census_joint.parquet", 2)
r["M1"] = [x[2] for x in L]; r["G"] = q.G.values; r = r.merge(pd.read_parquet("data/dynamics/nssbulk/NssMasses.parquet", columns=["source_id", "m1", "m2"]).rename(columns=dict(m1="dm1", m2="dm2")), on="source_id", how="left"); r.to_parquet("data/dynamics/vol/census_joint.parquet")
print(r.sort_values("m2d_lo", ascending=False)[["source_id", "G", "plx", "M1", "n", "nrv", "P_lo", "P", "P_hi", "e", "f_lo", "f", "f_hi", "rvj", "A", "m2d_lo", "m2d", "m2", "dm1", "dm2"]].round(2).head(45).to_string())
