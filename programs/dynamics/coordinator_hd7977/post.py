# Independent posterior for HD 7977: companion position from the residual image + acceleration + jerk + 1991 position.
import numpy as np
rng=np.random.default_rng(1); GM=4*np.pi**2; plx=13.21; D=1000/plx; K=4.74047
def run(N=4_000_000,chunk=1_000_000,useTyc=True,useJerk=True,M2rng=(.08,1.0),infl=1.0,phot=None):
    out=[];W=[]
    for _ in range(N//chunk):
        M1=rng.normal(1.10,.06,chunk); M2=rng.uniform(*M2rng,chunk); M=M1+M2
        X=rng.normal(224,12,chunk)/plx; pa=np.radians(rng.normal(241,3,chunk)); rE,rN=X*np.sin(pa),X*np.cos(pa); rs=X
        # orbit prior: log-uniform a (3-1000 au), uniform e, isotropic -> sample z log-uniform-ish and bound velocity, weight 1/|...|
        z=rng.choice([-1,1],chunk)*rs*np.tan(np.radians(rng.uniform(0,88,chunk))); r=np.hypot(rs,z); wz=1/np.cos(np.arctan(np.abs(z)/rs))**2*1.0  # jacobian dz/dtheta
        ve=np.sqrt(2*GM*M/r); v=ve*rng.uniform(0,1,chunk)**(1/3); mu=rng.uniform(-1,1,chunk); ph=rng.uniform(0,2*np.pi,chunk)
        vE,vN,vz=v*np.sqrt(1-mu**2)*np.cos(ph),v*np.sqrt(1-mu**2)*np.sin(ph),v*mu
        E=v*v/2-GM*M/r; a=-GM*M/(2*E); lp=-1.5*np.log(np.maximum(a,1e-6))*1.0  # phase-space uniform -> approx log a prior; density ~ 1/r^1.5-like
        aE,aN=GM*M2*rE/r**3*plx,GM*M2*rN/r**3*plx                       # accel of primary toward companion, mas/yr2
        c=((aE+.51)/(.05*infl))**2+((aN+.271)/(.06*infl))**2
        k=c<30
        if not k.any(): continue
        M1,M2,M,rE,rN,z,r,vE,vN,vz,a,c,lp,wz=[q[k] for q in(M1,M2,M,rE,rN,z,r,vE,vN,vz,a,c,lp,wz)]
        # integrate the relative orbit back 26.25 yr (leapfrog) and the mean primary motion
        p=np.array([rE,rN,z]); u=np.array([vE,vN,vz]); n=200; h=-26.25/n; f=M2/M; p0=p.copy(); u0=u.copy()
        acc=lambda p:-GM*M*p/np.maximum(np.sqrt((p**2).sum(0)),.3)**3
        A=acc(p)
        for _i in range(n): u=u+.5*h*A; p=p+h*u; A=acc(p); u=u+.5*h*A
        r3=r**3; rv=(p0*u0).sum(0); J=GM*M2*(u0/r3-3*p0*rv/r**5)*plx
        if useJerk: c=c+((J[0]+.18)/(.12*infl))**2+((J[1]-.25)/(.12*infl))**2
        # primary = cm - f*rel ; observed tangent pm of the primary at 2017.5 = pmcm - f*u0*plx
        pm1=np.array([-.537,-.262]); pmcm=pm1[:,None]+f*u0[:2]*plx
        mean=pmcm-f*(p0[:2]-p[:2])*plx/26.25                              # mean primary motion 1991.25-2017.5
        if useTyc: c=c+((mean[0]+.84)/.31)**2+((mean[1]-1.22)/.31)**2
        vr=27.5+rng.normal(0,1.0,len(M))+f*u0[2]*K; vt=K*np.hypot(*pmcm)/plx; d=D*vt/np.hypot(vt,vr); d+=0
        P=np.where(a>0,np.abs(a)**1.5/np.sqrt(M),np.inf)
        w=np.exp(-.5*c+lp)*wz; out.append(np.array([d,M2,P,a,r])); W.append(w)
    o=np.concatenate(out,1); w=np.concatenate(W); w/=w.sum(); ess=1/(w**2).sum()
    def pc(x,q): i=np.argsort(x); return np.interp(q,np.cumsum(w[i]),x[i])
    print("tyc",useTyc,"jerk",useJerk,"infl",infl,"M2",M2rng,"| ESS %.0f | d %s | M2 %s | P %s yr | P(<0.1)=%.1e P(<0.5)=%.1e P(<1)=%.1e"%(ess,pc(o[0],[.05,.5,.95]).round(2),pc(o[1],[.05,.5,.95]).round(2),pc(o[2],[.05,.5,.95]).round(0),w[o[0]<.1].sum(),w[o[0]<.5].sum(),w[o[0]<1].sum()))
import sys
for kw in (dict(),dict(useJerk=False),dict(useTyc=False),dict(useTyc=False,useJerk=False),dict(infl=2),dict(M2rng=(.35,.65)),dict(M2rng=(.35,.65),useTyc=False,useJerk=False)): run(**kw); sys.stdout.flush()
