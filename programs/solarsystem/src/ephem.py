"""Perturber tables at the Gauss-Legendre collocation nodes of a fixed TCB grid. TCB-compatible au and days."""
import numpy as np, re, sys, os
from jplephem.spk import SPK
E='data/solarsystem/eph/'
AU=149597870.7; LB=1.550519768e-8; TDB0=-6.55e-5; JD0=2455197.5; C_AUD=299792.458*86400/AU
GMP=dict(sun=132712440041.279419,mer=22031.868551,ven=324858.592,ear=398600.435507,moo=4902.800118,mar=42828.375816,
         jup=126712764.1,sat=37940584.8418,ura=5794556.4,nep=6836527.10058,plu=975.5)
PL=['mer','ven','ear','moo','mar','jup','sat','ura','nep','plu']
K=1/(1-LB)                                   # TDB-compatible to TCB-compatible length and GM
GMS=GMP['sun']*86400**2/AU**3*K
GMPL=np.array([GMP[p] for p in PL])*86400**2/AU**3*K
def tcb2tdb(t):                              # t: TCB days since JD0; returns TDB days since JD0
    return t-LB*((JD0-2443144.5003725)+t)+TDB0/86400
def ast_gm():
    d={}
    for l in open(E+'iom.txt'):
        m=re.search(r'(\d{7})\s+([0-9.]+[Ee][-+]?\d+)\s*$',l)
        if m: d[int(m.group(1))]=float(m.group(2))
    return d
class Eph:
    def __init__(s,de='de440.bsp',ast=True):
        s.k=SPK.open(E+de); s.a=SPK.open(E+'sb441-n373s.bsp') if ast else None
        if ast:
            gm=ast_gm(); s.seg={x.target:x for x in s.a.segments if x.target in gm and x.start_jd<JD0+1600 and x.end_jd>JD0+3700}; s.ids=np.array(sorted(s.seg))
            s.gma=np.array([gm[i] for i in s.ids])*K
    def _p(s,c,t,jd,fr,vel):
        q=s.k[c,t]
        if vel:
            p,v=q.compute_and_differentiate(jd,fr); return p,v
        return q.compute(jd,fr)
    def planets(s,t):
        """barycentric au: sun (3,n), planets (10,3,n)"""
        td=tcb2tdb(np.atleast_1d(t)); g=lambda c,b:s._p(c,b,JD0,td,False)/AU*K
        sun=g(0,10); emb=g(0,3)
        out=[g(0,1),g(0,2),emb+g(3,399),emb+g(3,301)]+[g(0,i) for i in range(4,10)]
        return sun,np.array(out)
    def sunearth(s,t):
        """barycentric positions and velocities (au, au/d) of Sun and Earth"""
        td=tcb2tdb(np.atleast_1d(t)); f=lambda c,b:s._p(c,b,JD0,td,True)
        a=f(0,10); e=f(0,3); m=f(3,399)
        return a[0]/AU*K,a[1]/AU,(e[0]+m[0])/AU*K,(e[1]+m[1])/AU
    def asteroids(s,t,sun):
        """barycentric au (na,3,n); segments are heliocentric"""
        td=tcb2tdb(np.atleast_1d(t))
        return np.array([s.seg[i].compute(JD0,td)[:3]/AU*K for i in s.ids])+sun
S=8
def gauss():
    x,w=np.polynomial.legendre.leggauss(S); return (x+1)/2,w/2
def coll():
    """nodes c, and matrices so that x(c_i)=x0+c_i h v0+h^2 sum A2[i,j] f_j, v=v0+h sum A1 f; end weights b1,b2; monomial coefs L"""
    c,_=gauss(); V=np.vander(c,S,increasing=True); L=np.linalg.inv(V)   # L[k,j]: coef of theta^k in Lagrange poly j
    k=np.arange(S)
    I1=lambda th:np.array([[np.sum(L[:,j]*t**(k+1)/(k+1)) for j in range(S)] for t in np.atleast_1d(th)])
    I2=lambda th:np.array([[np.sum(L[:,j]*t**(k+2)/((k+1)*(k+2))) for j in range(S)] for t in np.atleast_1d(th)])
    return c,I1(c),I2(c),I1(1.)[0],I2(1.)[0],L
def table(h,t0=1656.,t1=3688.,de='de440.bsp'):
    fn=f'data/solarsystem/eph/tab_{de[:5]}_h{h}.npz'
    if os.path.exists(fn):
        z=np.load(fn); return {k:z[k] for k in z.files}
    e=Eph(de); c,*_=coll(); n=int(round((t1-t0)/h)); T=(t0+h*np.arange(n)[:,None]+h*c[None]).ravel()
    sun,pl=e.planets(T); ast=e.asteroids(T,sun)
    d=dict(t0=t0,h=h,n=n,sun=sun.T.copy(),pl=np.moveaxis(pl,2,0).copy(),ast=np.moveaxis(ast,2,0).copy(),ids=e.ids,gma=e.gma)
    # integrated solar acceleration not needed: barycentric frame
    np.savez(fn,**d); return d
if __name__=='__main__':
    g=ast_gm(); print(len(g),sorted(g.items(),key=lambda x:-x[1])[:12]); 
    for h in (8.,1.):
        d=table(h); print(h,{k:np.shape(v) for k,v in d.items()})
