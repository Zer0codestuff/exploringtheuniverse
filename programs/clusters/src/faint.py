"""DataLink sample (G 16.05 to 17.6, chosen for orbit-like excess noise): neighbour mask, wide.py statistic, full vet."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import bhscan as B, vet as V, nbmask as N, wide as W
s = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); e = pd.concat([pd.read_parquet(f) for f in glob.glob("data/clusters/ep/f2/*.parquet")]).drop_duplicates(["source_id", "tid"]); O = []
for i, g in e.groupby("source_id"):
    if i not in s.index: continue
    g = g.sort_values("t"); g = g[~N.hit(N.neigh(s.cluster[i], i), g.th.values)]
    if (~g.bl).sum() < 25: O.append(dict(id=i, n=len(g))); continue
    try: a = W.test(g, s.D[i]); z = V.vet(g, s.D[i], 1.) if max(a["T7"], a["To"]) > 25 else {}
    except Exception as x: continue
    O.append(dict(id=i, cl=s.cluster[i], G=s.phot_g_mean_mag[i], rrh=s.rrh[i], mem=s.mem[i], drv=s.drv[i], n=a["n"], T7=a["T7"], To=a["To"], Pw=a["P"], Aw=a["A"], P=z.get("P"), e=z.get("e"), A=z.get("A"), Am9=z.get("Amin9"), Am25=z.get("Amin25"), Sh=z.get("S_h23"), s2=z.get("s2"), plxf=z.get("plx_free"), D=s.D[i], Sp=z.get("S_free0")))
d = pd.DataFrame(O); pd.set_option("display.width", 250); print(len(e.source_id.unique()), "stars, usable", d.T7.notna().sum(), "members", d.mem.sum()); print(d[(d.T7 > 30) | (d.To > 40)].sort_values("Am9", ascending=False).round(2).to_string())
