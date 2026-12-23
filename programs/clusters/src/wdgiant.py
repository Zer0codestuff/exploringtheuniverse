"""Round 8, goal 2: candidates without evolved primaries."""
import numpy as np, pandas as pd
R="data/clusters/r8/"; x=pd.read_parquet(R+"wdcand3.parquet"); c=pd.read_parquet("data/clusters/oc/clusters.parquet").set_index("ID"); x["MG"]=x.Gm-5*np.log10(x.dist50/10)-.84*c.AV50.reindex(x.ID).values; x["bp0"]=x.col-.42*c.AV50.reindex(x.ID).values
ms=np.interp(x.M1,[.5,.6,.8,1,1.2,1.5,2,2.5],[9.3,8.3,6.4,5.1,4.1,3.1,1.9,1.1]); to=(x.ag>=3)&(x.MG<ms-.5); x["evo"]=to|((x.bp0>.9)&(x.MG<3.5)); x=x[x.true]
print("evolved primaries among candidates", x[x.cand].groupby("ag").evo.sum().tolist(), "of", x[x.cand].groupby("ag").size().tolist()); y=x[~x.evo]
for a in range(5): d=y[y.ag==a]; w=d[d.dark]; print(a,"orbits",len(d),"candidates",int(d.cand.sum()),"dark",len(w),"rate %.4f"%(len(w)/len(d)),"M2 below 0.75, 0.75-1.1, above:",[int((w.M2<.75).sum()),int(w.M2.between(.75,1.1).sum()),int((w.M2>1.1).sum())])
