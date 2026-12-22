"""Does the family side test of Zenodo 25466873 survive a background control? Their selection and statistic, on their published A2 (members with a DR4 axis) and on ours (bins of the first sample)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); import famsys as S,famlook as L
MD='+ node, perihelion'; ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); rng=np.random.default_rng(3)
def load_z():
    d=pd.read_csv('data/solarsystem/zen/x/makale/asteroit_itme_olcumleri.csv').rename(columns=dict(number='num',s2='s',expected_A2_at_k1='ex')); d=d.drop(columns=['node']).join(ph[['ap','ep','sip','famn','e','node']],on='num'); q=d.groupby('sample').G.transform(lambda v:np.digitize(v,v.quantile([.25,.5,.75]))); d['gq']=q+5*(d['sample']=='first'); return d
def load_o(ex):
    d=S.allc(L.FIRST).rename(columns=dict(A2s='A2')); d['A2']*=100; d['s']*=100; z=np.where(d.a<2.5,0,np.where(d.a<2.82,1,2)); D=1329/np.sqrt(np.array([.18,.12,.08])[z])*10**(-d.H/5); d['ex']=ex(D,d.a); d['gq']=np.digitize(d.H,d.H.quantile([.25,.5,.75])); return d
def slope(y,s,X,g,boot=1000,fam=None):
    g=pd.factorize(g)[0]; w=1/s**2; n=g.max()+1; f=lambda i:(lambda W,w_,X_,y_,g_:((w_*(X_-(np.bincount(g_,w_*X_,n)/W)[g_])*y_).sum()/(w_*(X_-(np.bincount(g_,w_*X_,n)/W)[g_])**2).sum()))(np.bincount(g[i],w[i],n)+1e-300,w[i],X[i],y[i],g[i]); b=[f(rng.integers(len(y),size=len(y))) for _ in range(boot)]; out=[f(np.arange(len(y))),np.std(b)]
    if fam is not None:
        W=np.bincount(g,w); xc=X-(np.bincount(g,w*X)/W)[g]; h=pd.factorize(fam)[0]; a,c=np.bincount(h,w*xc*y),np.bincount(h,w*xc*xc); j=rng.integers(len(a),size=(4000,len(a))); out.append((a[j].sum(1)/c[j].sum(1)).std())
    return out
def sel_f(d):
    c=ph[ph.famn.notna()].sort_values('H').groupby('famn').ap.first(); q=d[d.famn.notna()].copy(); q['da']=q.ap-q.famn.map(c); q=q[q.da.notna()&(q.groupby('famn').num.transform('size')>=50)]; box={f:(c[f],h.ap.quantile(.02)-c[f],h.ap.quantile(.98)-c[f],h.ep.median(),h.sip.median()) for f,h in q.groupby('famn')}; third=q.da.abs().groupby(q.famn).quantile(1/3); return q[q.da.abs()>q.famn.map(third)],box,third
def sel_b(d,box,third):
    b=d[d.famn.isna()&d.ap.notna()]; R=[]
    for f,(ac,lo,hi,ep,sp) in box.items(): m=b[((b.ep-ep).abs()<.05)&((b.sip-sp).abs()<.05)].copy(); m['da']=m.ap-ac; m['famn']=f; R.append(m[(m.da>lo)&(m.da<hi)&(m.da.abs()>third[f])])
    m=pd.concat(R); return m.sample(frac=1,random_state=1).drop_duplicates('num')          # an asteroid in several boxes is given to one of them at random
def go(nm,d):
    d=d[(d.A2/d.s).abs()<5]; d=d[np.isfinite(d[['ap','e','inc','H','s','ex']].astype(float)).all(1)].reset_index(drop=True); b=d[d.famn.isna()].rename(columns=dict(A2='A2s')); p=S.fit(b,MD); h=rng.random(len(b))<.5; pat=S.predict(p,d.rename(columns=dict(A2='A2s')),MD); ho=np.empty(len(b)); ho[h]=S.predict(S.fit(b[~h],MD),b[h],MD); ho[~h]=S.predict(S.fit(b[h],MD),b[~h],MD); pc=pat.copy(); pc[b.index.values]=ho; d['c']=d.A2-pc
    w=1/b.s**2; print('%s: %d asteroids, %d outside families; smooth pattern rms %.1f e-16, held-out chi2 gain %.0f'%(nm,len(d),len(b),pat.std()*10,(w*b.A2s**2).sum()-(w*(b.A2s-ho)**2).sum())); q,box,t=sel_f(d); k=sel_b(d,box,t); r={}
    for lab,m in (('family side',q),('background side',k)):
        for col,cl in (('A2','as published'),('c','corrected')): r[lab,cl]=v=slope(m[col].values,m.s.values,(np.sign(m.da)*m.ex).values,(m.famn*10+m.gq).values,fam=m.famn.values); print('   %-16s %-13s n %6d  k %.3f +- %.3f (resampled asteroids), +- %.3f (resampled families)'%(lab,cl,len(m),*v))
    for cl in ('as published','corrected'): a,b_=r['family side',cl],r['background side',cl]; e=np.hypot(max(a[1:]),max(b_[1:])); print('   difference %-13s %.3f +- %.3f'%(cl,a[0]-b_[0],e))
if __name__=='__main__':
    z=load_z(); f=z[(z.ex>0)]; X=np.c_[np.ones(len(f)),np.log(f.diameter_km),np.log(f.a),(f.a>2.5),(f.a>2.82)]; co=np.linalg.lstsq(X,np.log(f.ex),rcond=None)[0]; r=np.log(f.ex)-X@co; print('their expected force as a law in D and a: exponents',co.round(3),'rms',r.std().round(3))
    ex=lambda D,a:np.exp(np.c_[np.ones(len(D)),np.log(D),np.log(a),a>2.5,a>2.82]@co); go('Zenodo A2, members with DR4 axis',z); go('Our A2, first 14 bins',load_o(ex))
