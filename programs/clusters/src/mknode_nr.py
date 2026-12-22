"""Tables and figure of nodes/nitrogen-rich-giants-two-origins"""
import sys, io, contextlib, numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/clusters/src/dr19f.py").read())
O = "nodes/nitrogen-rich-giants-two-origins/"; R = []
for t, s in (("first", a), ("new", b)):
    s = s[(s.cef == 0) & s.Ce.notna()]; q = pd.DataFrame(dict(source_id=s.index, sample=t, n_rich=s.rich.astype(int).values, G=s.g_.round(2).values, dist_kpc=s.D.round(3).values, feh=s.feh_.round(2).values, n_fe=s.dr3.map(sel.N).round(2).values, c_fe=s.dr3.map(sel.C).round(2).values, ce_fe=s.Ce.round(2).values, al_fe=s.Al.round(2).values, vphi=s.vphi.round(0).values, det=s.k.values, false=s.b.values, exposure=s.e.round(3).values, period_yr=np.where(s.k == 1, s.P.round(2), np.nan), amplitude=np.where(s.k == 1, s.A.round(2), np.nan))); R.append(q)
T = pd.concat(R); T.to_csv(O + "stars.csv.gz", index=False); print(T.groupby(["sample", "n_rich"]).agg(n=("det", "size"), k=("det", "sum")))
with contextlib.redirect_stdout(io.StringIO()): exec(open("programs/clusters/src/dr19e.py").read())
f[["gaia_dr3_source_id", "fe_h", "logg", "N", "C", "Ce", "Al", "vphi", "NR"]].round(3).assign(NR=f.NR.astype(int)).to_csv(O + "field_giants.csv.gz", index=False); kn = k.reset_index(); kn["cluster"] = [c.name.values[int(i)] if "name" in c else i for i in kn.gc]; kn[["cluster", "n", "nr", "feh"]].round(2).to_csv(O + "cluster_giants.csv", index=False); print(kn)
