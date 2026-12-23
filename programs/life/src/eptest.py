"""Run the single-visit test on all lone peaks (and dips as null) that have epoch spectra."""
import os, sys, numpy as np, pandas as pd, rvsio as R, vet, epochline as X, gsget
d = pd.read_parquet(R.D + "l1v.parquet"); q = vet.lone(d); o = []
for x in q.itertuples():
    p = f"{gsget.DIR}{x.source_id}.parquet"
    if not os.path.exists(p) or not len(pd.read_parquet(p, columns=["transit_id"])): continue
    r = X.test(x.source_id, x.wb, sgn=x.sgn)
    if r: r.update(sgn=x.sgn, wl=x.wl, S=x.S1, sn=x.sn, grvs=x.grvs, teff=x.teff, rv=x.rv, flag=x.flag, nccd=x.nccd, npk=x.npk, chi=x.chi, w8=x.S3 / x.S1); o.append(r)
o = pd.DataFrame(o); o["L3"] = (o.half > 3.5) & (o.Zm2 > 5); o.to_parquet(R.D + "l3.parquet"); pd.set_option("display.width", 250)
for s in (1, -1):
    g = o[o.sgn == s]; print(s, len(g), "pass", g.L3.sum()); print(g[g.L3 | (s > 0)].sort_values("S", key=abs, ascending=False).drop(columns=["sgn"]).head(70 if s > 0 else 15).round(2).to_string())
