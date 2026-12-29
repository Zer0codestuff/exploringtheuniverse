"""Measured diameters with their real scatter. The single values are joined to five independent experiments (IRAS, AKARI, WISE, occultations, resolved shapes); each gets one offset
and one scatter from its differences to the others in this sample (maximum likelihood, reference: resolved shapes). -> data/solarsystem/dens/diam.csv"""
import json,sys,numpy as np,pandas as pd; from scipy.optimize import minimize
D='data/solarsystem/dens/'; C=json.load(open(D+'diam.json')); p=pd.read_parquet('data/solarsystem/cat/phys.parquet').set_index('number')
X=['IRAS','AKARI','WISE','OCC','SHAPE']
def ex(m,b):
    if b.startswith(('Tedesco','Ryan+2010')): return 'IRAS'
    if b.startswith(('Usui','Alí-Lagoa+2018')): return 'AKARI'
    if b.startswith(('Masiero','Nugent','Mainzer','Hung','MacLennan','Pravec','Alí-Lagoa+2013','Alí-Lagoa+2016','Myhrvold')): return 'WISE'
    if m in('OCC','Occ'): return 'OCC'
    if m in('ADAM','LC+OCC','LC+Occ','LC+IM','SAGE','KOALA','SPACE','TE-IM','TE-Occ','Interferometry'): return 'SHAPE'
R=[]
for n,v in C.items():
    d={}
    for x in v:
        e=ex(x['method'],x['shortbib']); y=x['diameter']
        if e and y and y>0: d.setdefault(e,{}).setdefault(x['shortbib'],[]).append(np.log(y))
    R.append(dict(num=int(n),**{e:np.median([np.median(z) for z in q.values()]) for e,q in d.items()},**{'n_'+e:sum(map(len,q.values())) for e,q in d.items()}))
r=pd.DataFrame(R).set_index('num').reindex(columns=X+['n_'+x for x in X]); Y=r[X].values; print('bodies',len(r),'with',{x:int(r[x].notna().sum()) for x in X})
lead=np.array([np.nanmedian(y) for y in Y]); ok=np.isfinite(Y); L0=np.log(100)
def nll(q,slope=False,full=False):
    o=np.r_[q[:4],0.]; s=np.exp(q[4:9]); g=np.r_[q[9:13],0.] if slope else np.zeros(5); Z=Y-o-g*(lead[:,None]-L0); w=np.where(ok,1/s**2,0.); W=w.sum(1); m=np.where(ok,Z*w,0).sum(1)/W; c=np.where(ok,(Z-m[:,None])*np.sqrt(w),0)
    if full: return m,1/np.sqrt(W),c
    k=ok.sum(1)>1; h=2.5; rho=np.where(np.abs(c)<h,c*c,2*h*np.abs(c)-h*h); return .5*rho[k].sum()-.5*np.where(ok,np.log(w+1e-300),0)[k].sum()+.5*np.log(W[k]).sum()
def fit(sl): f=minimize(nll,np.r_[np.zeros(4),np.full(5,np.log(.06)),np.zeros(4*sl)],args=(sl,),method='BFGS'); return f
a=fit(0); b=fit(1); eb=np.sqrt(np.diag(b.hess_inv)); print('offset to shapes (percent)',dict(zip(X,np.r_[a.x[:4],0].round(3)*100))); print('scatter (percent)',dict(zip(X,(np.exp(a.x[4:9])*100).round(1)))); print('slope of the offset with ln D',dict(zip(X,zip(b.x[9:13].round(3),eb[9:13].round(3)))),'gain in lnL',round(a.fun-b.fun,1))
m,s,c=nll(a.x,False,True); r['lnD']=m; r['s']=s; r['nexp']=ok.sum(1); r['worst']=np.abs(c).max(1); r['D']=np.exp(m)
for x in X: r['c_'+x]=r[x]-dict(zip(X,np.r_[a.x[:4],0]))[x]
r['cplx']=p.cplx.reindex(r.index); r['pV']=p.pV.reindex(r.index); q=r.cplx; r['grp']=np.select([q.isin(['C','Ch','B']),q.isin(['P','D','T','Z'])|((q=='X')&(r.pV<.1)),q.isin(['S','K','L','A','R','V']),q.isin(['M','E'])|((q=='X')&(r.pV>=.1))],['C','P','S','M'],''); r.to_csv(D+'diam.csv',float_format='%.5f'); print('median error of D (percent)',round(100*np.median(s),1),'only one experiment',int((r.nexp==1).sum())); print(pd.crosstab(r.grp,pd.cut(r.D,[0,40,60,80,100,150,250,2000])).to_string())
