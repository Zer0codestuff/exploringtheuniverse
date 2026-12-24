"""Efficiency of the DR4 search per GROUP of transits (gaps below 0.6 d), from the objects designated after January 2025. P(found | k detected transits): e2 for k = 2, e3 for k >= 3. Number of detected transits from eff_curve. Posterior on a grid (flat priors) -> eps_post.npz"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; D='data/solarsystem/unk/'
def groups(n):                                   # n: name,t,p ; returns per group P(k=2), P(k>=3)
    n=n.sort_values(['name','t']); new=(n.name!=n.name.shift())|(n.t.diff()>.6); g=new.cumsum().values; o=[]
    for (nm,k),x in n.groupby([n.name.values,g],sort=False):
        d=np.zeros(4); d[0]=1.
        for p in x.p.values: d=np.array([d[0]*(1-p),d[1]*(1-p)+d[0]*p,d[2]*(1-p)+d[1]*p,d[3]+d[2]*p])
        o.append((nm,k,len(x),d[2],d[3],x.t.min(),x.t.max()))
    return pd.DataFrame(o,columns=['name','g','n','p2','p3','t0','t1'])
if __name__=='__main__':
    n=pd.read_csv(D+'eff_new_match.csv'); G=groups(n); n=n.sort_values(['name','t']); n['g']=((n.name!=n.name.shift())|(n.t.diff()>.6)).cumsum().values; f=n[n.kind=='unidentified'].groupby('g').size(); G['nf']=G.g.map(f).fillna(0); m=pd.read_parquet(D+'mpcorb.parquet').drop_duplicates('name').set_index('name'); 
    for c in ('H','a','e','i'): G[c]=G.name.map(m[c])
    G['q']=G.a*(1-G.e); print('groups',len(G),'expected k=2',G.p2.sum().round(1),'k>=3',G.p3.sum().round(1),'found >=2',(G.nf>=2).sum(),'one',(G.nf==1).sum()); print(G[G.nf>0].round(2).to_string()); print('q below 1.666:'); print(G[(G.q<1.666)&(G.p2+G.p3>.05)].round(2).to_string())
    e=np.linspace(0,1,101); E2,E3=np.meshgrid(e,e,indexing='ij'); L=np.zeros(E2.shape); F=(G.nf>=2).values
    for a,b,h in zip(G.p2,G.p3,F): p=a*E2+b*E3; L+=np.log(np.where(h,p,1-p)+1e-12)
    P=np.exp(L-L.max()); P/=P.sum(); np.savez(D+'eps_post.npz',e=e,P=P); q=lambda w:[float(np.interp(x,np.cumsum(w),e)) for x in (.05,.16,.5,.84,.95)]; print('e2',np.round(q(P.sum(1)),2),'e3',np.round(q(P.sum(0)),2)); G.to_csv(D+'eps_groups.csv',index=False)
