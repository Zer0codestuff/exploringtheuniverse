"""Test of the position offsets (rule in LOG.md 2026-12-22 23:57): smooth A2 pattern of non-family asteroids before and after the correction, separately for odd numbers (not used in the solution) and even numbers."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,warnings,glob; warnings.filterwarnings('ignore'); import famsys as S
from sysmap import lam
def table():
    x=np.concatenate([np.load(f)['x'] for f in sorted(glob.glob('data/solarsystem/sb/a?.npz'))]); d=pd.DataFrame(x,columns=['bin','num','A2o','eo','A2c','ec','A3c','e3c','f','drop']); d['num']=d.num.astype(int); d['bin']=d.bin.astype(int); return d.drop_duplicates('num')
def full():
    a=S.allc(range(20)); d=table(); return a.drop(columns=['bin']).merge(d,on='num')
def pat(b,y,e):
    """held-out chi2 gain of the smooth model, and rms of the model"""
    q=b.assign(A2s=b[y]); k=1.4826*np.median(np.abs(q.A2s/q[e]-np.median(q.A2s/q[e]))); q['s']=q[e]*k; q=q[(q.A2s/q.s).abs()<5].reset_index(drop=True); h=np.random.default_rng(1).random(len(q))<.5; r=np.empty(len(q)); MD='+ node, perihelion'
    for g in (h,~h): r[~g]=S.predict(S.fit(q[g],MD),q[~g],MD)
    w=1/q.s**2; return dict(n=len(q),scale=k,gain=(w*q.A2s**2).sum()-(w*(q.A2s-r)**2).sum(),rms=np.sqrt(np.average(r**2,weights=w))*1e3,mean=np.average(q.A2s,weights=w)*1e3,emean=1e3/np.sqrt(w.sum()))
if __name__=='__main__':
    d=full(); d=d[(d.f<3)&(d['drop']<.2)]; b=d[d.famn.isna()]; print(len(d),'non-family',len(b)); po=S.fit(b[b.num%2==0].assign(A2s=lambda q:q.A2o,s=lambda q:q.eo),'+ node, perihelion')
    for nm,q in (('odd (independent)',b[b.num%2==1]),('even (used)',b[b.num%2==0])):
        for lab,y,e in (('before','A2o','eo'),('after','A2c','ec')): r=pat(q,y,e); L=lam(S.predict(po,q,'+ node, perihelion'),q[y].values,q[e].values); print('%-18s %-6s n %6d error scale %.3f  held-out chi2 gain %7.0f  pattern rms %.1f e-16  mean %.1f +- %.1f  lambda on the old pattern %.3f +- %.3f'%(nm,lab,r['n'],r['scale'],r['gain'],r['rms'],r['mean'],r['emean'],*L[:2]))
    print('median error before %.3f after %.3f; clipped share before/after'%(d.eo.median(),d.ec.median()))
