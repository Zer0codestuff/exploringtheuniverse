"""Smooth systematic of A2 with the orbit, fitted on non-family asteroids only, and the family clock after removing it. Rules in LOG.md."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); import famclock as F,famlook as L; from final import load
MODELS={'zone const':0,'zone quadratic a':1,'zone quad a + e,i,H':2,'zone quad a + quad e,i,H + cross':3,'+ node, perihelion':4,'+ cubic a, data span':5}; ZE=[0,2.06,2.502,2.825,9]
def allc(sel):
    c,g,K=load(); c=c[g&c.bin.isin(sel)&(c.a<3.6)][['num','bin','H','a','e','inc','nG','ngp','A2s','eA2s','n_A2']].copy(); c['s']=c.eA2s*K['A2']; ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number')
    c=c.join(ph[['ap','ep','sip','famn','D','node']],on='num'); c['D']=c.D.astype(float).fillna(1329/np.sqrt(.15)*10**(-c.H/5)); c=c[c.ap.notna()&((c.A2s/c.s).abs()<5)]; n=2*np.pi/(365.25*c.a**1.5); c['q']=2e-13/(n*c.a**2*(1-c.e**2))*365.25e6; return c
def back(sel): c=allc(sel); return c[c.famn.isna()].reset_index(drop=True)
def design(b,md):
    k=MODELS[md]; z=np.digitize(b.ap,ZE)-1; a=(b.ap.values-np.array([1.93,2.3,2.65,3.1])[z])/.15; e=(b.e.values-.14)/.07; i=(np.minimum(b.inc.values,35)-8)/6; h=b.H.values-15.5; o=np.ones(len(b)); X=[o]
    if k>=1: X+=[a,a*a]
    if k>=2: X+=[e,i,h]
    if k>=3: X+=[e*e,i*i,h*h,a*e,a*i,a*h,e*i]
    if k>=4: n=np.radians(b.node.values.astype(float)); s_=np.sin(np.radians(b.inc.values))/.13; X+=[np.sin(n),np.cos(n),s_*np.sin(n),s_*np.cos(n),a*np.sin(n),a*np.cos(n),e*np.sin(n),e*np.cos(n)]
    if k>=5: g=np.log(b.ngp.values/300.); X+=[a**3,g,g*a,g*g,np.log(b.nG.values/25.)]
    X=np.array(X).T; return (X[:,:,None]*(z[:,None,None]==np.arange(4))).reshape(len(b),-1)
def fit(b,md): X=design(b,md); w=1/b.s.values**2; return np.linalg.solve((X*w[:,None]).T@X+1e-3*np.eye(X.shape[1]),(X*w[:,None]).T@b.A2s.values)
def predict(p,b,md): return design(b,md)@p
def kap(b,full=False):
    """the background version of the statistic: every non-family asteroid inside the box and V of a family"""
    ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); R=[]
    for f,(ti,to,k) in {**F.AGE,**F.EXTRA}.items():
        s=ph[ph.famn==f]; ac=float(s.ap[s.D<30].median()) if f==158 else float(ph.ap.get(f)); m=b[((b.ep-s.ep.median()).abs()<.05)&((b.sip-s.sip.median()).abs()<.05)].copy(); m['x0']=m.ap-ac; m['T']=np.where(m.x0<0,ti,to); m['exp']=m.x0/m['T']; m['famn']=f; R.append(m[(m.x0*m.D/(k*1e-4*m['T'])).abs()<1.2])
    m=pd.concat(R,ignore_index=True).sort_values('num').drop_duplicates('num').reset_index(drop=True)
    if full: return m
    return L.slope((m.A2s*m.q).values,m.exp.values,(1/(m.s*m.q)**2).values,L.halves(m,2))
