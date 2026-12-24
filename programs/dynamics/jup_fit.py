"""Goal J: deflection model and fit. Shared factors per planet: m (main term, extra to general relativity), q (flattening term, extra), l (position of the lens: 0 retarded, 1 instantaneous), one nuisance spline in time (attitude) and an across-scan slope per passage"""
import sys,glob,numpy as np,pandas as pd
sys.path[:0]=['programs/allsky','programs/dynamics'];from jup_pass import place,S as EPH,C as CL
AU=1.495978707e11;c0=299792458.;MAS=np.degrees(1)*3.6e6
GM=dict(jupiter=1.26686531e17,saturn=3.7931207e16);J2=dict(jupiter=(.014736,7.1492e7),saturn=(.016291,6.033e7));POLE=dict(jupiter=(268.057,64.495),saturn=(40.589,83.537))
def triad(ra,de):
    a,d=np.radians(ra),np.radians(de);z=0*a;return np.stack([-np.sin(a),np.cos(a),z],-1),np.stack([-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],-1),np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],-1)
def model(planet,pra,pde,dist,jd,ra,de,th):
    """along-scan deflection [mas] of a star at ra, de by the planet at pra, pde: main, flattening, derivative for the instantaneous position; b [arcsec], along and across distance [arcsec]"""
    e,n,p=triad(pra,pde);s=triad(ra,de)[2];k=(s*p).sum(-1);x,y=(s*e).sum(-1)/k,(s*n).sum(-1)/k;b=np.hypot(x,y);sn,cs=np.sin(th),np.cos(th)
    D=4*GM[planet]/c0**2/(dist*AU)*MAS;f=D/b**2;main=f*(x*sn+y*cs)*(1+np.cos(b))/2
    j,R=J2[planet];w=triad(*[np.array(v) for v in POLE[planet]])[2];px,py=(w*e).sum(-1),(w*n).sum(-1);a=j*(R/(dist*AU))**2
    # psi = D [ln b + a/2 * Re((px+i py)^2 / z^2)*...]: gradient by complex numbers, z = x + i y
    z=x+1j*y;P=(px+1j*py)**2;g=np.conj(-a*P/z**3)*D;quad=g.real*sn+g.imag*cs
    v=(EPH[planet](jd+.01)-EPH[planet](jd-.01))/.02;ps=p*dist[...,None] if np.ndim(dist) else p*dist;dv=v*(dist/CL)[...,None] if np.ndim(dist) else v*dist/CL
    sx,sy=(dv*e).sum(-1)/dist,(dv*n).sum(-1)/dist;h=1e-7
    def al(X,Y):r2=X*X+Y*Y;return D*(X*sn+Y*cs)/r2
    inst=(al(x-h*sx,y-h*sy)-al(x+h*sx,y+h*sy))/(2*h)
    as_=np.degrees(3600);return main,quad,inst,b*as_,(x*sn+y*cs)*as_,(x*cs-y*sn)*as_
def solve(t,B,r,sig,ac,knot=20.,slope=True,clip=4.5):
    """one passage: t seconds, B (n,k) shared columns -> normal matrix and vector with the nuisance removed"""
    N=[np.ones(len(t))]
    if knot:
        u=(t-t.min())/knot;m=max(int(np.ceil(u.max())),1);u*=m/max(u.max(),1e-9);N=[np.clip(1-abs(u-i),0,None) for i in range(m+1)]
    if slope:N.append(ac/1800.)
    N=np.stack(N,1);w=1/sig**2;k=np.ones(len(t),bool)
    for it in range(4):
        W=w*k;A=(N.T*W)@N+np.eye(N.shape[1])*1e-3;c=np.linalg.solve(A,(N.T*W)@r);z=(r-N@c)/sig;k2=abs(z)<clip
        if (k2==k).all():break
        k=k2
    W=w*k;A=(N.T*W)@N+np.eye(N.shape[1])*1e-3;K=(N.T*W)@B;M=(B.T*W)@B-K.T@np.linalg.solve(A,K);v=(B.T*W)@r-K.T@np.linalg.solve(A,(N.T*W)@r);return M,v,k.sum(),(~k).sum(),(z[k]**2).mean()
