import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/clusters/src"); sys.path.insert(0,"."); import rvcheck as V, wideana as W, one, nbmask as N
R=pd.read_csv("data/clusters/rvcheck.csv"); R=R[R.es<=.3]; q=W.load(); q=q[(q.kind=="data")].drop_duplicates("source_id").set_index("source_id"); ep=one.epochs(list(R.source_id)); r=np.random.default_rng(4); orig=V.rv; real=R.set_index("source_id"); O=[]
def perm(i):
    d=orig(i).copy(); p=r.permutation(len(d)); d[["radial_velocity","radial_velocity_error"]]=d[["radial_velocity","radial_velocity_error"]].values[p]; return d
V.rv=perm
for i,g in ep.groupby("source_id"):
    g=g.sort_values("t"); g=g[~N.hit(N.neigh(q.cluster[i],i),g.th.values)]
    for _ in range(8): z=V.check(i,g,q.D[i],q.P[i]); O.append((i,z["c0"]-z["cfix"],abs(z["s"]),(z["c0"]-z["cfix"])/z["c0"]))
O=pd.DataFrame(O,columns=["id","dchi","s","fr"]); print("stars",len(R),"real: chi2 improves",(R.dchi>0).sum(),"|s| within .6-1.4",R.s.abs().between(.6,1.4).sum(),"dchi>9",(R.dchi>=9).sum()); print("shuffled: improves",(O.dchi>0).mean(),"dchi>9",(O.dchi>9).mean(),"|s| .6-1.4 and improves",(O.s.between(.6,1.4)&(O.dchi>9)).mean(), "n",len(O))
g=O.groupby("id").dchi.max(); print("real above every shuffle:",(real.dchi.reindex(g.index)>g).sum()); x=R[R.dchi>0]; w=1/(x.es**2+.1**2); print("weighted mean |s|",(w*x.s.abs()).sum()/w.sum(),"+-",w.sum()**-.5)
