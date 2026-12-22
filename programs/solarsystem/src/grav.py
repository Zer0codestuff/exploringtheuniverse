"""Tests of gravity with all asteroids together. For every asteroid the effect of small changes of the laws on the joint data is a drift of the orbit away from the fitted one:
 0 GR   fraction added to the 1PN perihelion precession of the Sun (0 = general relativity)      1 J2S  change of the solar J2 in 1e-7
 2 GDOT Gdot/G in 1e-12 per yr      3..5 SPIN rigid rotation of the star frame against the dynamical frame, uas/yr (equatorial x, y, z)
 6 BELT extra mass spread like the main belt, unit 1e-11 solar masses      7 DM uniform dark density around the Sun, unit 1e-19 g/cm3
Columns come from the stored state partials: a rigid turn of the orbit about its pole by angle phi at fixed mean anomaly is dx = phi h x x, dv = phi h x v at the reference epoch.
grav.py BIN -> data/solarsystem/grav/gXX.npz: per asteroid the reduced normal equations of the 8 parameters (orbit, photocentre and encounter masses projected out), real and 4 sign-flip nulls."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, time, os, ephem as E
from census import flip
YR=365.25; UAS=np.pi/180/3600e6; GM=E.GMS; C=E.C_AUD; SP=np.array([np.cos(np.radians(63.87))*np.cos(np.radians(286.13)),np.cos(np.radians(63.87))*np.sin(np.radians(286.13)),np.sin(np.radians(63.87))]); RS=695700./E.AU
NAMES=['GR','J2S','GDOT','WX','WY','WZ','BELT','DM']
BF='data/solarsystem/cat/beltforce.npz'
def beltforce():
    """radial acceleration (au/d2) in the mean plane, averaged over longitude, from 1e-11 solar masses spread like the modelled asteroids"""
    if not os.path.exists(BF):
        L=np.load('data/solarsystem/eph/long/libpv.npy',mmap_mode='r'); import pandas as pd; g=pd.read_parquet('data/solarsystem/eph/lib.parquet').gm.values; k=np.arange(0,L.shape[1],L.shape[1]//60); X=np.array(L[:,k,:3]).reshape(-1,3); w=np.repeat(g,len(k)); w=w/w.sum(); rng=np.random.default_rng(1); r=np.linspace(.2,6,117); F=np.zeros(len(r)); m=np.random.default_rng(2).choice(len(X),60000,p=w); X=X[m]
        eps=np.radians(23.44); Z=X@np.array([0,-np.sin(eps),np.cos(eps)]); R2=np.hypot(X@np.array([1,0,0]),X@np.array([0,np.cos(eps),np.sin(eps)])); ph=(np.arange(720)+.5)*2*np.pi/720
        for i,q in enumerate(r):
            for z in (0,.1*q,.2*q):
                d2=R2[:,None]**2+q*q-2*R2[:,None]*q*np.cos(ph[None])+(Z[:,None]-z)**2+.03**2; F[i]+=((R2[:,None]*np.cos(ph[None])-q)/d2**1.5).mean()/3
        np.savez(BF,r=r,F=F*GM*1e-11)
    z=np.load(BF); return z['r'],z['F']
def precess(Rf,a,e):
    """perihelion rate (rad/d) from a radial acceleration Rf(r)"""
    u=(np.arange(720)+.5)*2*np.pi/720; r=a*(1-e*np.cos(u)); cf=(np.cos(u)-e)/(1-e*np.cos(u)); n=np.sqrt(GM/a**3); return -np.sqrt(1-e*e)/(n*a*e)*np.mean(Rf(r)*cf*r/a)
def columns(p,x,v):
    r=np.linalg.norm(x); h=np.cross(x,v); hn=np.linalg.norm(h); u=h/hn; a=1/(2/r-v@v/GM); ec=np.cross(v,h)/GM-x/r; e=np.linalg.norm(ec); n=np.sqrt(GM/a**3); q=a*(1-e*e); dt=p.t-p.tg
    turn=lambda w: np.r_[np.cross(w,x),np.cross(w,v)]; PT=lambda s: p.Ps@s
    H=PT(turn(u)); ci=u@SP; k=1.5*n*1e-7*(RS/q)**2; br,bF=beltforce(); rho=1e-19*(E.AU*1e5)**3/1.98841e33*GM   # GM per au3
    gr=3*n*GM/(C*C*q); along=PT(np.r_[v,-GM*x/r**3]); size=PT(np.r_[x,-v/2]); g=1e-12/YR
    col=[dt*gr*H, dt*PT(turn(-k*ci*SP+k/2*(5*ci*ci-1)*u)), -g*dt*size-.5*g*dt**2*along]
    # star frame turning by +w moves the measured positions by -w x u: same as turning the orbit by -w
    col+=[-dt*UAS/YR*PT(turn(w)) for w in np.eye(3)]
    col+=[dt*precess(lambda s:np.interp(s,br,bF),a,e)*H, dt*precess(lambda s:-4/3*np.pi*rho*s,a,e)*H]
    return np.array(col).T,a,e
def one(d,rng):
    p=J.fit(d); 
    if p.f>5 or p.nG<12 or p.ngp<25: return None
    x,v=J.helio(d); X,a,e=columns(p,x,v); z,B=p.base(X); K=X.shape[1]; Q=J.orth(B[:,:-K]); M=B[:,-K:]; 
    for _ in range(2): M=M-Q@(Q.T@M)
    r=z-Q@(Q.T@z); s2=max(1.,(r**2).sum()/max(1,len(r)-Q.shape[1])); c,*_=p.solve(); N=M.T@M/s2; o=[M.T@r/s2]; y0=p.y.copy()
    for _ in range(4): p.y=flip(p,c,rng); z,_=p.base(X); o.append(M.T@(z-Q@(Q.T@z))/s2)
    p.y=y0; return np.r_[d['num'],a,e,d['H'],p.f,s2,p.nG,p.ngp],N,np.array(o)
def main(b):
    rng=np.random.default_rng(b); R=[];N=[];V=[]; t0=time.time(); os.makedirs('data/solarsystem/grav',exist_ok=True)
    for part in (0,1):
        J.JD=('data/solarsystem/joint/','data/solarsystem/rep/')[part]
        if not os.path.exists(f'{J.JD}b{b:02d}.npz'): continue
        B=J.Bin(b); med=np.array([np.median(np.abs(B.gh[B.ga[i]:B.ga[i+1],4:6]).max(1)) if B.ga[i+1]>B.ga[i]+5 else np.nan for i in range(len(B.rec))])
        for j,i in enumerate(np.flatnonzero((np.diff(B.a)>=12)&(np.diff(B.ga)>=25)&(B.rec[:,1]>0)&(med<=3))):
            try: w=one(B.get(i),rng)
            except Exception as ex: print('fail',B.rec[i,1],repr(ex)[:80],flush=True); continue
            if w: R.append(w[0]);N.append(w[1]);V.append(w[2])
            if j%1000==0: print(b,part,j,round(time.time()-t0),flush=True)
            if len(sys.argv)>2 and j>=int(sys.argv[2]): break
    np.savez(f'data/solarsystem/grav/g{b:02d}.npz',R=np.array(R),N=np.array(N),V=np.array(V)); print('grav',b,'done',len(R),round(time.time()-t0),flush=True)
if __name__=='__main__':
    for b in ([int(sys.argv[1])] if sys.argv[1]!='all' else range(20)):
        if os.path.exists(f'data/solarsystem/joint/b{b:02d}.npz') and not os.path.exists(f'data/solarsystem/grav/g{b:02d}.npz'): main(b)
