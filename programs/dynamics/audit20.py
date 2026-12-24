"""Audit of faint-nitrogen-stars-low-mass: wide companions of the 43 stars against ordinary dwarfs matched in distance, G and colour, same DR3 query"""
import re,sys,glob,numpy as np,pandas as pd;src=open('programs/dynamics/audit18.py').read();a,b=src.split("with ThreadPoolExecutor(4)");exec(a)
def comp(i):
    try:(_,s,w)=one((i,''))
    except Exception as e:return i,None,None
    if s is None:return i,None,None
    if not len(w):return i,s.Plx,-1
    w=w[w.Source!=i];th=np.hypot((w.RA_ICRS-s.RA_ICRS)*np.cos(np.radians(s.DE_ICRS)),w.DE_ICRS-s.DE_ICRS)*3600;sep=th/s.Plx*1000;dv=np.hypot(w.pmRA-s.pmRA,w.pmDE-s.pmDE)*4.7405/s.Plx;ev=np.hypot(w.e_pmRA,w.e_pmDE)*4.7405/s.Plx;zp=(w.Plx-s.Plx)/np.hypot(w.e_Plx,s.e_Plx);k=(abs(zp)<3.5)&(dv<1.5*np.sqrt(1774*1.2/sep.clip(lower=1))+3*ev);return i,s.Plx,[(int(x),round(float(y)),round(float(g),1)) for x,y,g in zip(w.Source[k],sep[k],w.Gmag[k])]
def go(ids):
    with ThreadPoolExecutor(5) as E:return list(E.map(comp,ids))
R=go([i for i,_ in ids]);print('nitrogen-rich: answered',sum(r[1] is not None for r in R),'empty tables',sum(r[2]==-1 for r in R if r[1] is not None));print([r for r in R if r[2] not in(None,-1,[])])
S=pd.read_parquet(N+'stars.parquet');p=pd.concat([pd.read_parquet(f) for f in glob.glob(N+'raw/patch*.parquet')]).drop_duplicates('source_id').merge(S[['source_id','rs','r0']],on='source_id');p=p[p.rs.abs()<.15]
t=K[K.source_id.isin(n.source_id)];cid=[]
for r in t.itertuples():d=(np.log(p.parallax/r.parallax)/.15)**2+((p.bp_rp-r.bp_rp)/.06)**2;cid+=p.source_id[d.nsmallest(9).index].tolist()
P=pd.Series([r[1] for r in R[17:]]).dropna()
for x in P:u=p[~p.source_id.isin(cid)];u=u[abs(np.log(u.parallax/x))<.12];cid+=u.sample(min(5,len(u)),random_state=1).source_id.tolist()
Q=go(cid);ok=[r for r in Q if r[2] not in(None,)];print('control: answered',len(ok),'with a companion',sum(isinstance(r[2],list) and len(r[2])>0 for r in ok),'empty',sum(r[2]==-1 for r in ok));z=[c for r in ok if isinstance(r[2],list) for c in r[2]];print('separations',sorted(c[1] for c in z));print('distances of the 27 [pc]',(1000/P).round(0).tolist())
