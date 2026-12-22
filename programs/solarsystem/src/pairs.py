"""Same asteroid, same days: ATLAS position minus the position of another survey. The orbit cancels. Fit of the difference on the star motion."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; import atlas as A; from joint import code
def pair(d,a,b,dtmax=3.):
    """for every point of a the nearest point of b of the same asteroid"""
    ka=np.flatnonzero(a);kb=np.flatnonzero(b); T=d['num']*1000.+(d['t']-1990); kb=kb[np.argsort(T[kb])]; x=T[kb]; j=np.clip(np.searchsorted(x,T[ka]),1,len(x)-1); j=np.where(np.abs(x[j]-T[ka])<np.abs(x[j-1]-T[ka]),j,j-1); m=np.abs(x[j]-T[ka])<dtmax/365.25; i,k=ka[m],kb[j[m]]; o=np.argsort(np.abs(T[i]-T[k])); _,u=np.unique(k[o],return_index=True); return i[o][u],k[o][u]
def fit(d,i,k,M,comp,T0=2015.5):
    P=[];r=[];s=[];g=[];n=[]; y=np.floor(d['t'][i]).astype(int)-2010
    for c in comp: P.append(-A.pmat(d['ra'][i],d['de'][i],M)[:,c]*(d['t'][i]-T0)); r.append(d['R'][i][:,c]-d['R'][k][:,c]); s.append(np.hypot(d['s'][i][:,c],d['s'][k][:,c])); g.append(y*2+c); n.append(d['num'][i])
    P,r,s,g,n=map(np.concatenate,(P,r,s,g,n)); c,H=A.lsq(P[:,None],r,s,g,n); return c[0],H[:,0].std()
if __name__=='__main__':
    d=A.load(); M=A.field(); S=lambda *a:np.isin(d['st'],[code(s) for s in a]); at=S('T05','T08','M22','W68')&(d['cat']==86)
    print('factor on the star motion since the catalogue epoch (1: a uses unmoved stars and b does not)')
    for nm,a,b,T0 in (('ATLAS - Catalina G96 (DR2)',at,S('G96')&(d['cat']==86),2015.5),('ATLAS - Pan-STARRS',at,S('F51','F52'),2015.5),('ATLAS - ZTF',at,S('I41'),2015.5),('Catalina G96 (DR2) - Pan-STARRS',S('G96')&(d['cat']==86),S('F51','F52'),2015.5),('T05 - T08',S('T05')&(d['cat']==86),S('T08'),2015.5),('ATLAS north - ATLAS south',S('T05','T08')&(d['cat']==86),S('M22','W68'),2015.5),('G96 (UCAC4) - Pan-STARRS',S('G96')&(d['cat']==113),S('F51','F52'),2000.),('703 (UCAC4) - Pan-STARRS',S('703')&(d['cat']==113),S('F51','F52'),2000.)):
        for dt in (1.,4.):
            i,k=pair(d,a,b,dt)
            if len(i)<200: print(nm,dt,'few',len(i)); continue
            print('%-32s within %.0f d  pairs %6d asteroids %5d  both %.2f +- %.2f  RA %.2f +- %.2f  Dec %.2f +- %.2f'%(nm,dt,len(i),len(np.unique(d['num'][i])),*fit(d,i,k,M,(0,1),T0),*fit(d,i,k,M,(0,),T0),*fit(d,i,k,M,(1,),T0)),flush=True)
