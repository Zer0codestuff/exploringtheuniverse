"""Coordinator check of HD 15249, own model and own sampler (least squares from random starts, then dynesty). Epoch loader is shared; everything after it is separate.
Model: 5 astrometric terms + Kepler photocentre orbit; epoch velocities; Hipparcos 1991.25 position and motion. Companion dark (photocentre = star)."""
import os, sys; os.environ["OMP_NUM_THREADS"]="1"; sys.path.insert(0,"."); sys.path.insert(0,"nodes/hd15249-dark-companion/lib")
import numpy as np, dynesty
from scipy.optimize import least_squares, brentq
from gdr4 import epochs as ep
S=4633684295458208128; b=ep.load(S); raw=ep.fetch([S])[S]; r=ep.fetch([S],"EPOCH_PARAMETERS_RVS_SINGLE")[S]
import orbit as O; tv,v,ev=O.rvget(r); t=b.t.values; s,c=np.sin(b.th.values),np.cos(b.th.values); w=b.w.values; sg=b.s.values
print(len(b),"transits;",len(tv),"velocities",v.min().round(2),v.max().round(2),"median err",np.median(ev).round(2)); 
ra0,de0=float(raw.ra0.iloc[0]),float(raw.dec0.iloc[0]); T=1991.25-2017.5
hx,hy=(35.35472441-ra0)*np.cos(np.radians(de0))*3.6e6,(-77.64551595-de0)*3.6e6; hp=(81.897,67.842)
print("Hipparcos offset from Gaia reference [mas]",round(hx,1),round(hy,1))
def ecc(M,e):
    M=(M+np.pi)%(2*np.pi)-np.pi; E=M+e*np.sin(M)
    for _ in range(80): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def xy(q,tt): E=ecc(2*np.pi*(tt-q[2])/np.exp(q[0]),q[1]); return np.cos(E)-q[1],np.sqrt(1-q[1]**2)*np.sin(E),E
def model(q,hip,rvs,jit,hs):
    """q: lnP, e, tau, ln a[mas], cos i, omega, Omega. Linear: da, dd, plx, pmra, pmdec, gamma; plx also scales velocity, solved by one inner iteration."""
    a=np.exp(q[3]); ci=q[4]; si=np.sqrt(max(1-ci*ci,0)); cw,sw,cO,sO=np.cos(q[5]),np.sin(q[5]),np.cos(q[6]),np.sin(q[6])
    A,B,F,G=a*(cw*cO-sw*sO*ci),a*(cw*sO+sw*cO*ci),a*(-sw*cO-cw*sO*ci),a*(-sw*sO+cw*cO*ci)
    x,y,_=xy(q,t); W=1/np.hypot(sg,jit); X=np.column_stack([s,c,b.fw.values,s*t,c*t])*W[:,None]; Y=(w-s*(B*x+G*y)-c*(A*x+F*y))*W
    if hip:
        h=[]; g=[]
        x0,y0,_=xy(q,np.array([T])); tt=T+np.linspace(-1.6,1.6,9); xx,yy,_=xy(q,tt); d=(tt-T); pr=((B*xx+G*yy)*d).sum()/(d*d).sum(); pd=((A*xx+F*yy)*d).sum()/(d*d).sum()
        h=[[1,0,0,T,0],[0,1,0,0,T],[0,0,0,1,0],[0,0,0,0,1]]; g=[hx-(B*x0+G*y0)[0],hy-(A*x0+F*y0)[0],hp[0]-pr,hp[1]-pd]; z=np.array([1,1,.84,.92])*hs
        X=np.vstack([X,np.array(h)/z[:,None]]); Y=np.concatenate([Y,np.array(g)/z])
    p,*_=np.linalg.lstsq(X,Y,rcond=None); R=Y-X@p; cov=np.linalg.inv(X.T@X)
    if rvs:
        _,_,E=xy(q,tv); K=4.740470*2*np.pi/np.exp(q[0])*a/p[2]*si; m=K*(-np.sin(E)*sw+np.sqrt(1-q[1]**2)*np.cos(E)*cw)/(1-q[1]*np.cos(E)); eV=np.hypot(ev,jv); g=((v-m)/eV**2).sum()/(1/eV**2).sum(); R=np.concatenate([R,(v-m-g)/eV]); 
        p=np.append(p,g)
    return R,p,np.linalg.slogdet(cov)[1]
jv=.0
lo=np.array([np.log(8),0,-60,np.log(20),-1,-np.pi,-np.pi]); hi=np.array([np.log(200),.95,60,np.log(2000),1,np.pi,np.pi])
def best(hip,rvs,jit,n=60,seed=0,hs=1.):
    g=np.random.default_rng(seed); o=None
    for _ in range(n):
        q0=lo+g.random(7)*(hi-lo); q0[0]=np.log(g.uniform(15,70)); q0[2]=g.uniform(-30,30); q0[3]=np.log(g.uniform(50,300)); q0[1]=g.uniform(.1,.8)
        try: z=least_squares(lambda q:model(q,hip,rvs,jit,hs)[0],q0,bounds=(lo-1e-9-np.array([0,0,60,0,0,9,9]),hi+np.array([0,0,60,0,0,9,9])),x_scale=[.1,.1,2,.1,.1,.3,.3],max_nfev=300)
        except Exception: continue
        if o is None or z.cost<o.cost: o=z
    return o
def mass(q,plx): return np.exp(q[3])**3/plx**3/np.exp(q[0])**2           # M2^3/(M1+M2)^2 when dark
def m2(f,m1): return brentq(lambda m:m**3/(m1+m)**2-f,1e-3,200)
X5=np.column_stack([s,c,b.fw.values,s*t,c*t]); q_=lambda j,D:(lambda W:(((w*W-(D*W[:,None])@np.linalg.lstsq(D*W[:,None],w*W,rcond=None)[0])**2).sum()))(1/np.hypot(sg,j))
print("no orbit: chi2 5-par %.0f, 7-par %.0f, 9-par %.0f"%(q_(0,X5),q_(0,np.column_stack([X5,s*t**2,c*t**2])),q_(0,np.column_stack([X5,s*t**2,c*t**2,s*t**3,c*t**3]))))
# Best fits (60 random starts each, 12 minutes): astrometry+velocities P 33.8 e 0.457 f(m) 0.436 -> 1.32 Msun; astrometry+Hipparcos P 40.2 e 0.504 f(m) 0.515 -> 1.45; all P 41.0 e 0.507 f(m) 0.518 -> 1.45 (host 0.98).
# The nested-sampling posterior was too slow; the error comes from the curvature of chi2 with a velocity jitter, below.
jv=.5; g=np.random.default_rng(5)
for hip,hs in ((1,1.),(1,3.),(0,1.)):
    P0=41. if hip else 33.8; z=None
    for sd in range(8):
        y=best(hip,1,0.,n=4,seed=sd,hs=hs); z=y if z is None or y.cost<z.cost else z
    J=z.jac; C=np.linalg.inv(J.T@J); Q=g.multivariate_normal(z.x,C,4000); Q=Q[(np.abs(Q[:,4])<1)&(Q[:,1]>0)&(Q[:,1]<.95)]; ff=np.array([mass(q,model(q,hip,1,0.,hs)[1][2]) for q in Q]); M=np.array([m2(f,m1) for f,m1 in zip(ff,g.normal(.98,.07,len(ff)))])
    R,p,_=model(z.x,hip,1,0.,hs); print("Hipparcos %s x%.0f: cost %.1f best P %.1f f(m) %.3f; P [%.1f, %.1f]  f(m) %.3f [%.3f, %.3f]  M2 %.2f [%.2f, %.2f]  P(>1.38) %.2f"%((bool(hip),hs,z.cost,np.exp(z.x[0]),mass(z.x,p[2]))+tuple(np.exp(np.percentile(Q[:,0],[2.5,97.5])))+tuple(np.percentile(ff,[50,2.5,97.5]))+tuple(np.percentile(M,[50,2.5,97.5]))+((M>1.38).mean(),)),flush=True)
