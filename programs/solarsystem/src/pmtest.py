"""Are the reference stars' proper motions missing? Residual = -k * (mean proper motion of field stars at that place) * (t - catalogue epoch). k = 1: missing, 0: applied."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,os; from astropy_healpix import healpy as hp; from joint import code; import jlib as J
def field():
    f='data/solarsystem/fam/pmfield.parquet'
    if not os.path.exists(f):
        from gdr4 import tap; q=tap.tap("select gaia_healpix_index(3,source_id) as h, avg(pmra) as mra, avg(pmdec) as mde, count(*) as n from gaiadr3.gaia_source where random_index < 40000000 and phot_g_mean_mag between 13 and 17 and abs(pmra)<100 and abs(pmdec)<100 group by h"); q.to_parquet(f)
    q=pd.read_parquet(f).set_index('h'); m=np.full((768,2),np.nan); m[q.index.values.astype(int)]=q[['mra','mde']].values; return m
def fitk(t,ra,de,R,s,T0,M):
    """R: residuals RA and Dec (arcsec), rows n x 2. Fit k with a free constant per coordinate, and k per coordinate"""
    mu=M[hp.ang2pix(8,np.pi/2-np.radians(de),ra,nest=True)]; o=[]; dt=(t-T0)[:,None]*np.ones((1,2)); P=-mu*dt/1e3
    def f(P,R,s,g):
        w=1/s**2
        for _ in range(3):
            W=np.bincount(g,w); p=P-(np.bincount(g,w*P)/W)[g]; r=R-(np.bincount(g,w*R)/W)[g]; I=(w*p*p).sum(); k=(w*p*r).sum()/I; e=r-k*p; w=np.where(np.abs(e/s)<4,1/s**2,1e-12)
        q=w>1e-6; return k,np.sqrt((w[q]*e[q]**2).mean()/I)
    y=np.floor(t).astype(int); y-=y.min(); g=np.c_[y*2,y*2+1]
    return f(P.ravel(),R.ravel(),s.ravel(),g.ravel()),f(P[:,0],R[:,0],s[:,0],g[:,0]),f(P[:,1],R[:,1],s[:,1],g[:,1])
if __name__=='__main__':
    M=field(); x=np.load('data/solarsystem/sb/resid.npz')['x']; t=2010+x[:,1].astype(float)/365.25; st=x[:,2].astype(int); cat=x[:,11].astype(int); R=x[:,5:7].astype(float)+x[:,7:9]; s=x[:,9:11].astype(float); print('mean field at RA 0, Dec 0 and RA 180:',M[hp.ang2pix(8,np.pi/2,0.,nest=True)],M[hp.ang2pix(8,np.pi/2,np.pi,nest=True)])
    for nm,ss,c,T0 in (('ATLAS north, Gaia DR2',('T05','T08'),'V',2015.5),('ATLAS south, Gaia DR2',('M22','W68'),'V',2015.5),('Catalina G96, UCAC4',('G96',),'q',2000.),('Catalina 703, UCAC4',('703',),'q',2000.),('Catalina G96, UCAC2',('G96',),'r',2000.),('Catalina G96, Gaia DR2',('G96',),'V',2015.5),('Catalina 703, Gaia DR2',('703',),'V',2015.5),('Pan-STARRS, Gaia DR1',('F51','F52'),'U',2015.),('Pan-STARRS, cat X',('F51','F52'),'X',2016.),('Pan-STARRS, 2MASS',('F51',),'L',2000.),('ZTF, Gaia DR1',('I41',),'U',2015.),('PTF, SDSS DR9',('I41',),'N',2000.),('LINEAR, USNO-A2',('704',),'c',1980.)):
        q=np.isin(st,[code(a) for a in ss])&(cat==ord(c))
        if q.sum()<500: print(nm,'few',q.sum()); continue
        a,b,d=fitk(t[q],x[q,3].astype(float),x[q,4].astype(float),R[q],s[q],T0,M); print('%-26s n %6d years %.1f-%.1f  k %.2f +- %.2f   RA only %.2f +- %.2f   Dec only %.2f +- %.2f'%(nm,q.sum(),*np.percentile(t[q],[2,98]),*a,*b,*d))
