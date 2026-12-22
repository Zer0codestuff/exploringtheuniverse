import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/clusters/src"); import hazard as H, gctab as gt
from scipy.optimize import minimize_scalar
d=H.prepare(); D=d[d.kind=="data"]; I=d[(d.kind=="inj")]; n=I.groupby("source_id").size(); Id=I[I.det]; w=3/Id.source_id.map(n)*len(D)/D.source_id.isin(n.index).sum()
E=w.groupby(Id.cluster).sum(); K=D[D.det].groupby("cluster").size().reindex(E.index).fillna(0); c=gt.load().set_index("name").reindex(E.index)
Pn=dict(lsig=np.log10(c.sig0),lM=np.log10(c.M),lrhoh=c.lrhoh,lrhoc=c.lrhoc,lTrh=c.lTrh,Rgc=np.log10(c.Rgc),MF=c.MF,lvesc=np.log10(c.vesc),lrc=np.log10(c.rc)); Z=pd.DataFrame(Pn)
def L(z,K=K.values,E=E.values):
    ok=np.isfinite(z); k,e,z=K[ok],E[ok],z[ok]; l0=k.sum()*np.log(k.sum()/e.sum()); f=lambda b:-( (k*z).sum()*b - k.sum()*np.log((e*np.exp(b*z)).sum()/k.sum()) ); r=minimize_scalar(f,bounds=(-6,6),method="bounded"); return 2*(-r.fun-l0),r.x
print("clusters",len(E),"det",K.sum()); obs={k:L(Z[k].values) for k in Z}; print({k:(round(a,1),round(b,2)) for k,(a,b) in obs.items()})
r=np.random.default_rng(3); M=[]
for _ in range(2000):
    p=r.permutation(len(Z)); M.append([L(Z[k].values[p])[0] for k in Z])
M=np.array(M); i=list(Z).index("lrhoc"); print("p single lrhoc",(M[:,i]>=obs["lrhoc"][0]).mean(),"p max over properties",(M.max(1)>=max(v[0] for v in obs.values())).mean())
print("jackknife"); 
for x in K.sort_values(ascending=False).index[:8]: m=E.index!=x; print(x,int(K[x]),round(E[x]*K.sum()/E.sum(),1),[np.round(v,2) for v in L(Z.lrhoc.values[m],K.values[m],E.values[m])])
o=c.lrhoc; b=[-2,2.5,3.5,4.25,5,7]; g=pd.cut(o,b); print(pd.DataFrame(dict(k=K.groupby(g).sum(),e=E.groupby(g).sum())).assign(f=lambda x:100*x.k/x.e,ef=lambda x:100*np.sqrt(x.k)/x.e).round(2))
