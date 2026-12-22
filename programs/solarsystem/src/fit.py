"""Fit all asteroids of one HEALPix-like bin. Usage: fit.py BIN [outdir] [--limit N] [--ids a,b,c] [--h H]
Saves per-object normal equations (10 parameters) at the best ballistic orbit plus per-transit residuals and partials."""
import numpy as np, duckdb, sys, time, os, argparse, glob
sys.path.insert(0,'programs/solarsystem/src')
import ephem as E, core as K, numba as nb
MAS=K.MAS
def kepler_step(x,v,dt,mu=K.GMS):
    """universal variable two-body propagation"""
    r0=np.sqrt(x@x); v2=v@v; al=2/r0-v2/mu; s=np.sqrt(mu)*al*dt if al>0 else np.sqrt(mu)*dt/r0; rv=x@v/np.sqrt(mu)
    for _ in range(50):
        z=al*s*s
        if z>1e-8: Cz=(1-np.cos(np.sqrt(z)))/z; Sz=(np.sqrt(z)-np.sin(np.sqrt(z)))/z**1.5
        elif z<-1e-8: q=np.sqrt(-z); Cz=(np.cosh(q)-1)/(-z); Sz=(np.sinh(q)-q)/(-z)**1.5
        else: Cz=.5-z/24; Sz=1/6-z/120
        F=rv*s*s*Cz+(1-al*r0)*s**3*Sz+r0*s-np.sqrt(mu)*dt; dF=rv*s*(1-z*Sz)+(1-al*r0)*s*s*Cz+r0
        ds=F/dF; s-=ds
        if abs(ds)<1e-13: break
    z=al*s*s
    if z>1e-8: Cz=(1-np.cos(np.sqrt(z)))/z; Sz=(np.sqrt(z)-np.sin(np.sqrt(z)))/z**1.5
    elif z<-1e-8: q=np.sqrt(-z); Cz=(np.cosh(q)-1)/(-z); Sz=(np.sinh(q)-q)/(-z)**1.5
    else: Cz=.5-z/24; Sz=1/6-z/120
    f=1-s*s/r0*Cz; g=dt-s**3*Sz/np.sqrt(mu); X=f*x+g*v; r=np.sqrt(X@X)
    return X,np.sqrt(mu)/(r*r0)*(al*s**3*Sz-s)*x+(1-s*s/r*Cz)*v
class Tab:
    def __init__(s,h,de='de440.bsp'):
        d=E.table(h,de=de); s.h=float(d['h']); s.t0=float(d['t0']); s.n=int(d['n'])
        s.sun=np.ascontiguousarray(d['sun']); s.pl=np.ascontiguousarray(d['pl']); s.ast=np.ascontiguousarray(d['ast']); s.gma=d['gma']; s.ids=d['ids']
        s.eph=E.Eph(de,ast=False); s.vsun=s.eph.sunearth(np.array([2670.]))[1][:,0].copy()
        n=s.n; S=K.S; s.X0=np.zeros((n,3)); s.V0=np.zeros((n,3)); s.F=np.zeros((n,S,3)); s.Y0=np.zeros((n,3,K.NC)); s.W0=np.zeros((n,3,K.NC)); s.FY=np.zeros((n,S,3,K.NC))
        s.mind=np.zeros(len(s.ids))
class Obj:
    """observations of one object prepared for the fitter"""
    def __init__(o,eph,t,ra,de,pa,es,eds,cs,er,edr,cr,gx,gy,gz,tid,ccd,g):
        k=np.argsort(t,kind='stable'); t=t[k]; tid=tid[k]
        o.t=t; o.ra=np.radians(ra[k]); o.de=np.radians(de[k]); o.pa=np.radians(pa[k]); o.g=g[k]
        s_,c_=np.sin(o.pa),np.cos(o.pa)
        def al2(a,b,c,rho=None): return a*a*s_*s_+b*b*c_*c_+2*c*a*b*s_*c_
        # along-scan variance from the inverse covariance (conditional on the poorly known across-scan part)
        def cond(a,b,c):
            det=a*a*b*b*(1-c*c); iaa=b*b/det; idd=a*a/det; iad=-c*a*b/det
            return iaa*s_*s_+idd*c_*c_+2*iad*s_*c_
        o.w=cond(er[k],edr[k],cr[k]); o.ss=1/np.sqrt(cond(es[k],eds[k],cs[k]))
        o.ts=np.r_[0,np.flatnonzero(np.diff(tid))+1,len(t)].astype(np.int64); o.tid=tid[o.ts[:-1]]; o.nt=len(o.ts)-1
        sun,_,ear,_=eph.sunearth(t); o.xsun=np.ascontiguousarray(sun.T); o.xg=np.ascontiguousarray(ear.T+np.c_[gx[k],gy[k],gz[k]])
def run(T,o,x,v,k0,skip,ng,dov=True):
    ka=max(0,int((o.t[0]-0.1-T.t0)/T.h)-0); kb=min(T.n,int((o.t[-1]-T.t0)/T.h)+1); ka=min(ka,k0); kb=max(kb,k0)
    K.integrate(x,v,k0,ka,kb,T.h,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,skip,ng,0.,dov,T.X0,T.V0,T.F,T.Y0,T.W0,T.FY)
    R=np.zeros(o.nt); sg=np.zeros(o.nt); P=np.zeros((o.nt,K.NC+1)); geo=np.zeros((o.nt,7)); nu=np.zeros(o.nt,np.int64)
    K.observe(o.nt,o.ts,o.t,o.ra,o.de,o.pa,o.w,o.ss,o.xg,o.xsun,T.t0,T.h,k0,T.X0,T.V0,T.F,T.Y0,T.W0,T.FY,dov,R,sg,P,geo,nu)
    return R,sg,P,geo,nu
def solve(o,T,sv,ep,H,skip=-1,ng0=(0,0,0),free=(),nit=6,clip=5.,floor=None):
    """Gauss-Newton on the state (plus photocentre with prior plus optional non-gravitational terms)."""
    tm=0.5*(o.t[0]+o.t[-1]); k0=int(np.clip(round((ep-T.t0)/T.h),1,T.n-1)); tg=T.t0+k0*T.h
    x,v=kepler_step(sv[:3],sv[3:],tg-ep); s_,vs,_,_=T.eph.sunearth(np.array([tg])); x=x+s_[:,0]; v=v+vs[:,0]
    ng=np.array(ng0,float); Rk=1329/np.sqrt(0.15)*10**(-0.2*H)/2; ph=0.4*Rk; sph=0.4*Rk
    idx=np.r_[np.arange(6),np.array(free,int),9].astype(int); good=np.ones(o.nt,bool); last=None
    for it in range(nit):
        R,sg,P,geo,nu=run(T,o,x,v,k0,skip,ng)
        if not np.isfinite(R).all(): return None
        r=R-ph*P[:,9]; sc=np.r_[np.full(3,1e-7),np.full(3,1e-9),np.full(3,1e-13),1.]
        z=np.abs(r/sg); 
        if it>=2: 
            f=max(1.,1.48*np.median(z[nu>0])); good=(z<clip*f)&(nu>0)
        else:
            f=max(1.,np.median(z)); good=(nu>0)&(z<20*f)
        if good.sum()<6: return None
        A=(P*sc)[:,idx]/sg[:,None]; N=A[good].T@A[good]; b=A[good].T@(r[good]/sg[good]); N[-1,-1]+=(1/sph)**2; b[-1]+=(0.4*Rk-ph)/sph**2
        try: dq=np.linalg.solve(N,b)
        except np.linalg.LinAlgError: return None
        cov=np.linalg.inv(N); dd=dq*sc[idx]; x=x+dd[:3]; v=v+dd[3:6]; ph+=dd[-1]
        for a,i in enumerate(free): ng[i-6]+=dd[6+a]
        step=np.sqrt(dq@N@dq)
        if step<1e-2 and it>=3: break
    R,sg,P,geo,nu=run(T,o,x,v,k0,skip,ng)
    return dict(x=x,v=v,ng=ng,ph=ph,k0=k0,R=R,sg=sg,P=P,geo=geo,nu=nu,good=good,it=it,step=step,cov=cov*np.outer(sc[idx],sc[idx]),sph=sph,ph0=0.4*Rk)
COL="source_id,transit_id,observation_id%10 ccd,epoch,ra,dec,ra_error_systematic,dec_error_systematic,ra_dec_correlation_systematic,ra_error_random,dec_error_random,ra_dec_correlation_random,position_angle_scan,x_gaia_geocentric,y_gaia_geocentric,z_gaia_geocentric,g_mag"
def objects(b,ids=None,part=None):
    c=duckdb.connect(); c.execute("SET threads=1; SET memory_limit='1GB'")
    src=c.execute(f"select source_id,number_mp,denomination,epoch_state_vector ep,h_state_vector sv,extrapolated_mag em from 'data/solarsystem/src/SsoSource_{b:02d}_001.parquet' where h_state_vector is not null and type=3").df().set_index('source_id')
    fl=sorted(glob.glob(f'data/solarsystem/obs/SsoObservation_{b:02d}_*.parquet')); import pandas as pd; carry=None
    for i,f in enumerate(fl):
        w='' if ids is None else ' and source_id in (%s)'%','.join(map(str,ids))
        d=c.execute(f"select {COL} from '{f}' where astrometric_outcome_ccd=1 and al_pos_info=2 {w} order by source_id,epoch").df()
        if carry is not None: d=pd.concat([carry,d]).sort_values(['source_id','epoch'],kind='stable')
        if i<len(fl)-1 and len(d):
            la=d.source_id.isin([d.source_id.max(),d.source_id.min()]); carry=d[la]; d=d[~la]
        for s,q in d.groupby('source_id',sort=False):
            if s in src.index: yield s,src.loc[s],q
def mk(eph,q):
    a=[q[c].values for c in ['epoch','ra','dec','position_angle_scan','ra_error_systematic','dec_error_systematic','ra_dec_correlation_systematic','ra_error_random','dec_error_random','ra_dec_correlation_random','x_gaia_geocentric','y_gaia_geocentric','z_gaia_geocentric','transit_id','ccd','g_mag']]
    return Obj(eph,*a)
