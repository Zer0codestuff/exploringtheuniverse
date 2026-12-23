# independent check: does a singular isothermal ellipsoid (potential form) + shear reproduce four positions and fluxes?
import numpy as np
from scipy.optimize import least_squares
g=np.array([-0.821,0.382])
# pair: 81 mas; PA of the pair axis relative to galaxy direction from the log: 80 deg
obs3=np.array([-1.387,-0.420]); obs4=np.array([-1.109,1.150])
r=-g; pa_g=np.degrees(np.arctan2(g[0],g[1]))
def pair(pa,sep=0.081):
    d=np.array([np.sin(np.radians(pa)),np.cos(np.radians(pa))])*sep/2
    return d,-d
def alpha(x,b,e1,e2,g1,g2,gx,gy):
    dx,dy=x[0]-gx,x[1]-gy
    # elliptical potential psi=b*sqrt(x'^2(1-e)+y'^2(1+e)) general form
    q=np.sqrt(dx*dx*(1-e1)+dy*dy*(1+e1)-2*e2*dx*dy)
    ax=b*(dx*(1-e1)-e2*dy)/q+g1*dx+g2*dy
    ay=b*(dy*(1+e1)-e2*dx)/q+g2*dx-g1*dy
    return np.array([ax,ay])
def mag(x,p,h=1e-5):
    f=lambda y:np.array(y)-alpha(np.array(y),*p)
    J=np.array([(f([x[0]+h,x[1]])-f([x[0]-h,x[1]]))/(2*h),(f([x[0],x[1]+h])-f([x[0],x[1]-h]))/(2*h)]).T
    return 1/np.linalg.det(J)
def run(pa,shear=True):
    im=[*pair(pa),obs3,obs4]; sig=[0.004,0.004,0.015,0.025]
    best=None
    rng=np.random.default_rng(1)
    for k in range(60):
        p0=np.r_[0.9,rng.normal(0,.15,2),rng.normal(0,.08,2),g]
        def res(p):
            if not shear: p=np.r_[p[:3],0,0,p[5:]]
            s=[i-alpha(i,*p) for i in im]; m=[abs(mag(i,p)) for i in im]
            # linear image-plane residual: scaled by capped sqrt magnification
            w=[1/(si*max(1e-3,1/min(mi,300)**.5)) for si,mi in zip(sig,m)]
            c=np.average(s,axis=0,weights=[1/0.01**2]*4)
            return np.r_[np.concatenate([(si-c)*wi*0+ (si-c)/0.004 for si,wi in zip(s,w)]),(p[5:]-g)/0.03,p[1:3]/0.3,p[3:5]/0.1]
        try:o=least_squares(res,p0,max_nfev=400)
        except Exception: continue
        if best is None or o.cost<best.cost: best=o
    p=best.x.copy()
    if not shear:p[3:5]=0
    return best.cost*2,p,[mag(i,p) for i in im]
for off in (80,100,90):
    for s in (True,False):
        c,p,m=run(pa_g+off,s)
        rat=2.5*np.log10((abs(m[0])+abs(m[1]))/abs(np.array(m[2:])))
        print(off,s,'chi2 %.1f'%c,'b %.3f'%p[0],'e',np.round(p[1:3],3),'shear',np.round(p[3:5],3),'gal',np.round(p[5:],3),'mag',np.round(m,1),'dm3,4',np.round(rat,2))
