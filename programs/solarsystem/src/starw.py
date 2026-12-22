"""Which stars carry the ATLAS error: star motions by magnitude, the smooth part of the star field against its fine structure, and Galactic plane against pole."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; from astropy_healpix import healpy as hp; import atlas as A,total as TT; from joint import code; from astropy.coordinates import SkyCoord; import astropy.units as u
from astropy_healpix import HEALPix
N4=3072
def fields():
    d=pd.read_parquet('data/solarsystem/pm/fields.parquet'); F={}
    for g in range(9,19): q=d[d.g==g]; n=np.zeros(N4);s=np.zeros((N4,2)); h=q.h.values.astype(int); n[h]=q.n.values; s[h,0]=q.sra.values; s[h,1]=q.sde.values; F[g]=(n,s)
    return F
def mean(F,lo,hi,w=None):
    n=sum(F[g][0]*(1 if w is None else w[g]) for g in range(lo,hi)); s=sum(F[g][1]*(1 if w is None else w[g]) for g in range(lo,hi)); return s/np.maximum(n,1)[:,None],n
def spread(m,n):
    """mean over a field of view of about 5.4 deg: cell and its neighbours, weighted by star counts"""
    nb=HEALPix(16,'nested').neighbours(np.arange(N4)).T; o=m*n[:,None]; W=n.copy()
    for k in range(8): j=nb[:,k]; ok=j>=0; o[ok]+=.4*(m*n[:,None])[j[ok]]; W[ok]+=.4*n[j[ok]]
    return o/W[:,None]
def smooth(m,n,lmax=2):
    """solar motion and Galactic rotation seen as a smooth field: vector fit with products of direction cosines up to degree lmax, stars at |b|>0"""
    th,ph=hp.pix2ang(16,np.arange(N4),nest=True); x=np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)]).T; e=np.array([-np.sin(ph),np.cos(ph),0*ph]).T; q=np.array([-np.cos(th)*np.cos(ph),-np.cos(th)*np.sin(ph),np.sin(th)]).T; B=[]
    P=[np.ones(N4)]+[x[:,i] for i in range(3)]+([x[:,i]*x[:,j] for i in range(3) for j in range(i,3)][:-1] if lmax>1 else [])
    for p in P:
        for k in range(3): B.append(np.r_[p*e[:,k],p*q[:,k]])
    B=np.array(B).T; c,*_=np.linalg.lstsq(B,np.r_[m[:,0],m[:,1]],rcond=1e-10); f=B@c; return np.c_[f[:N4],f[N4:]]
def reg(d,q,Fs,T0=2015.5,const=True,comp=(0,1)):
    """fit of the residual on several star fields at once; one constant per station and coordinate"""
    p=hp.ang2pix(16,np.pi/2-np.radians(d['de'][q]),d['ra'][q],nest=True); st=np.unique(d['st'][q],return_inverse=True)[1]; dt=(d['t'][q]-T0); B=np.concatenate([np.array([-f[p,c]*dt for f in Fs]).T for c in comp]); r=np.concatenate([d['Z'][q][:,c] for c in comp]); s=np.concatenate([d['s'][q][:,c] for c in comp]); n=np.tile(d['num'][q],len(comp)); g=np.concatenate([st*2+c for c in comp]); c,H=A.lsq(B,r,s,g,n,200); w=1/s**2; G=g.max()+1; W=np.bincount(g,w,G); W[W==0]=1; cz=lambda v:v-(np.bincount(g,w*v,G)/W)[g]; e=cz(r)-np.array([cz(b) for b in B.T]).T@c; z=cz(r); ok=np.abs(e)/s<4; return c,H.std(0),((z[ok]**2-e[ok]**2)*w[ok]).sum()
if __name__=='__main__':
    d=A.load(); d['Z']=TT.total(d); F=fields(); S=lambda *a:np.isin(d['st'],[code(s) for s in a]); at=S('T05','T08','M22','W68')&(d['cat']==86); c0=S('G96','703')&(d['cat']==113)
    print('stars used    ATLAS: factor, chi2 gain | Catalina UCAC4: factor, chi2 gain')
    for lo,hi in ((9,11),(11,13),(12,14),(13,15),(14,16),(15,17),(16,18),(17,19),(9,17),(12,17),(9,19)):
        m,n=mean(F,lo,hi); f=spread(m,n); a=reg(d,at,[f]); b=reg(d,c0,[f],2000.); print('G %2d to %2d  %.3f +- %.3f %8.0f | %.3f +- %.3f %8.0f'%(lo,hi,a[0][0],a[1][0],a[2],b[0][0],b[1][0],b[2]),flush=True)
    m,n=mean(F,12,17); f=spread(m,n); s=smooth(f,n); print('rms of the star field %.2f mas/yr, fine part %.2f'%(np.sqrt((f**2).mean()),np.sqrt(((f-s)**2).mean())))
    a=reg(d,at,[s,f-s]); b=reg(d,c0,[s,f-s],2000.); print('smooth part and fine part fitted together: ATLAS smooth %.3f +- %.3f fine %.3f +- %.3f | Catalina UCAC4 smooth %.3f +- %.3f fine %.3f +- %.3f'%(a[0][0],a[1][0],a[0][1],a[1][1],b[0][0],b[1][0],b[0][1],b[1][1]))
    for nm,q in (('Pan-STARRS (null)',S('F51','F52')&(d['t']>2018.5)),('Catalina DR2 (null)',S('G96','703')&(d['cat']==86))): a=reg(d,q,[s,f-s]); print(nm,'smooth %.3f +- %.3f fine %.3f +- %.3f'%(a[0][0],a[1][0],a[0][1],a[1][1]))
    b_=np.abs(SkyCoord(d['ra']*u.rad,d['de']*u.deg).galactic.b.deg)
    for lo,hi in ((0,10),(10,20),(20,40),(40,60),(60,90)): q=at&(b_>=lo)&(b_<hi); a=reg(d,q,[f]); print('|b| %d to %d: mean star motion %.1f mas/yr, factor %.3f +- %.3f n %d'%(lo,hi,np.sqrt((f[hp.ang2pix(16,np.pi/2-np.radians(d['de'][q]),d['ra'][q],nest=True)]**2).sum(1).mean()),a[0][0],a[1][0],q.sum()))
