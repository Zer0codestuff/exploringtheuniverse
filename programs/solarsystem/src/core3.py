"""core.py plus extra perturbers and mass columns (unit: relative mass change dM/M0). Orbit fitter for DR4 asteroids: numba collocation integrator (8 Gauss nodes, order 16) with variational equations,
DE440 planets + 373 small-body perturbers, solar 1PN and J2, and per-transit along-scan observables.
Parameters q = [x,y,z,vx,vy,vz at the grid epoch, A1, A2, A3 (au/d^2 at 1 au, r^-2 law), photocentre coefficient]."""
import numpy as np, numba as nb
import ephem as E
c_,A1_,A2_,b1_,b2_,L_=E.coll(); S=E.S
GMS=E.GMS; C=E.C_AUD; RS=695700./E.AU; J2=2.2e-7
SPIN=np.array([np.cos(np.radians(63.87))*np.cos(np.radians(286.13)),np.cos(np.radians(63.87))*np.sin(np.radians(286.13)),np.sin(np.radians(63.87))])
MAS=180/np.pi*3600e3
@nb.njit(cache=True,fastmath=False)
def acc_main(x,v,xs,ng,out):
    # heliocentric Newton + 1PN + J2 + nongravitational. velocity relative to the Sun approximated by barycentric minus solar (tiny)
    d=x-xs; r2=d[0]*d[0]+d[1]*d[1]+d[2]*d[2]; r=np.sqrt(r2); k=GMS/(r2*r)
    rv=d[0]*v[0]+d[1]*v[1]+d[2]*v[2]; v2=v[0]*v[0]+v[1]*v[1]+v[2]*v[2]
    g=k/(C*C); a=4*GMS/r-v2
    sp=(d[0]*SPIN[0]+d[1]*SPIN[1]+d[2]*SPIN[2])/r; j=1.5*J2*RS*RS*k/r2
    for i in range(3): out[i]=-k*d[i]+g*(a*d[i]+4*rv*v[i])+j*((5*sp*sp-1)*d[i]-2*sp*r*SPIN[i])
    if ng[0]!=0 or ng[1]!=0 or ng[2]!=0:
        h=np.array([d[1]*v[2]-d[2]*v[1],d[2]*v[0]-d[0]*v[2],d[0]*v[1]-d[1]*v[0]]); hn=np.sqrt(h[0]**2+h[1]**2+h[2]**2)
        t=np.array([h[1]*d[2]-h[2]*d[1],h[2]*d[0]-h[0]*d[2],h[0]*d[1]-h[1]*d[0]])
        for i in range(3): out[i]+=(ng[0]*d[i]/r+ng[1]*t[i]/(hn*r)+ng[2]*h[i]/hn)/r2
@nb.njit(cache=True,fastmath=True)
def acc_pert(x,pl,gmp,ast,gma,skip,out):
    x0=x[0];x1=x[1];x2=x[2]; ax=0.;ay=0.;az=0.
    for p in range(gmp.shape[0]):
        a=pl[p,0]-x0;b=pl[p,1]-x1;c=pl[p,2]-x2; r2=a*a+b*b+c*c; k=gmp[p]/(r2*np.sqrt(r2)); ax+=k*a;ay+=k*b;az+=k*c
    for p in range(gma.shape[0]):
        a=ast[p,0]-x0;b=ast[p,1]-x1;c=ast[p,2]-x2; r2=a*a+b*b+c*c+1e-30; k=gma[p]/(r2*np.sqrt(r2)); ax+=k*a;ay+=k*b;az+=k*c
    if skip>=0:
        a=ast[skip,0]-x0;b=ast[skip,1]-x1;c=ast[skip,2]-x2; r2=a*a+b*b+c*c+1e-30; k=gma[skip]/(r2*np.sqrt(r2)); ax-=k*a;ay-=k*b;az-=k*c
    out[0]=ax;out[1]=ay;out[2]=az
@nb.njit(cache=True)
def gradB(x,v,xs,pl,gmp,G,B):
    G[:]=0
    d=x-xs; r2=(d*d).sum(); r=np.sqrt(r2); k=GMS/(r2*r)
    for i in range(3):
        for j in range(3): G[i,j]=3*k*d[i]*d[j]/r2
        G[i,i]-=k
    for p in range(gmp.shape[0]):
        a0=pl[p,0]-x[0];a1=pl[p,1]-x[1];a2=pl[p,2]-x[2]; q2=a0*a0+a1*a1+a2*a2; kk=gmp[p]/(q2*np.sqrt(q2)); e=(a0,a1,a2)
        for i in range(3):
            for j in range(3): G[i,j]+=3*kk*e[i]*e[j]/q2
            G[i,i]-=kk
    h=np.array([d[1]*v[2]-d[2]*v[1],d[2]*v[0]-d[0]*v[2],d[0]*v[1]-d[1]*v[0]]); hn=np.sqrt((h*h).sum())
    t=np.array([h[1]*d[2]-h[2]*d[1],h[2]*d[0]-h[0]*d[2],h[0]*d[1]-h[1]*d[0]])
    for i in range(3):
        B[i,0]=d[i]/r/r2; B[i,1]=t[i]/(hn*r)/r2; B[i,2]=h[i]/hn/r2
@nb.njit(cache=True)
def integrate(x0,v0,k0,ka,kb,h,sun,vsun,pl,gmp,ast,gma,skip,ng,exb,ex,gmx,cm,NC,dovar,X0,V0,F,Y0,W0,FY):
    """integrate from grid point k0 over steps [ka,kb). X0[k],V0[k]: state at the step's starting point (left if k>=k0, right if k<k0).
    F[k,i]: accelerations in node order along the direction of motion. Extra: additional perturber? (unused placeholder)"""
    n=X0.shape[0]
    for sgn in (1,-1):
        hh=h*sgn; x=x0.copy(); v=v0.copy()
        y=np.zeros((3,NC)); w=np.zeros((3,NC))
        for i in range(3): y[i,i]=1; w[i,3+i]=1
        f=np.zeros((S,3)); fp=np.zeros((S,3)); fy=np.zeros((S,3,NC)); prev=False; fx=np.zeros(3); nx=gmx.shape[0]; nmain=gma.shape[0]
        rng=range(k0,kb) if sgn==1 else range(k0-1,ka-1,-1)
        xn=np.zeros((S,3)); vn=np.zeros((S,3)); tmp=np.zeros(3); G=np.zeros((S,3,3)); B=np.zeros((S,3,NC-6))
        for k in rng:
            X0[k]=x; V0[k]=v
            # predictor: Kepler acceleration at linear extrapolation, iterate
            if not prev:
                acc_main(x,v-vsun,sun[k*S],ng,tmp)
                for i in range(S): f[i]=tmp
            else:
                fo=f.copy()
                # extrapolate the acceleration polynomial of the previous step to theta=1+c
                for i in range(S):
                    for d in range(3):
                        s=0.
                        for j in range(S): s+=EXT[i,j]*fo[j,d]
                        f[i,d]=s
            for it in range(12):
                err=0.
                for i in range(S):
                    for d in range(3):
                        s2=0.;s1=0.
                        for j in range(S): s2+=A2_[i,j]*f[j,d]; s1+=A1_[i,j]*f[j,d]
                        xn[i,d]=x[d]+c_[i]*hh*v[d]+hh*hh*s2; vn[i,d]=v[d]+hh*s1-vsun[d]
                for i in range(S):
                    ii=k*S+(i if sgn==1 else S-1-i)
                    if it<2 or it==4:
                        acc_pert(xn[i],pl[ii],gmp,ast[ii],gma,skip,fp[i])
                        for p in range(nx):
                            e0=ex[ii-exb*S,p,0]-xn[i,0];e1=ex[ii-exb*S,p,1]-xn[i,1];e2=ex[ii-exb*S,p,2]-xn[i,2]; r2=e0*e0+e1*e1+e2*e2; kk=gmx[p]/(r2*np.sqrt(r2))
                            fp[i,0]+=kk*e0;fp[i,1]+=kk*e1;fp[i,2]+=kk*e2
                    acc_main(xn[i],vn[i],sun[ii],ng,tmp)
                    for d in range(3):
                        z=tmp[d]+fp[i,d]; err=max(err,abs(z-f[i,d])); f[i,d]=z
                if err<1e-18 and it>=1: break
            prev=True; F[k]=f
            if dovar:
                Y0[k]=y; W0[k]=w
                for i in range(S):
                    ii=k*S+(i if sgn==1 else S-1-i); gradB(xn[i],vn[i],sun[ii],pl[ii],gmp,G[i],B[i])
                    for p in range(NC-9):
                        if cm[p]<nmain: e0=ast[ii,cm[p],0]-xn[i,0];e1=ast[ii,cm[p],1]-xn[i,1];e2=ast[ii,cm[p],2]-xn[i,2]; gm=gma[cm[p]]
                        else:
                            q_=cm[p]-nmain; e0=ex[ii-exb*S,q_,0]-xn[i,0];e1=ex[ii-exb*S,q_,1]-xn[i,1];e2=ex[ii-exb*S,q_,2]-xn[i,2]; gm=gmx[q_]
                        r2=e0*e0+e1*e1+e2*e2; kk=gm/(r2*np.sqrt(r2)); B[i,0,3+p]=kk*e0;B[i,1,3+p]=kk*e1;B[i,2,3+p]=kk*e2
                for it in range(5):
                    for i in range(S):
                        for m in range(NC):
                            u0=y[0,m]+c_[i]*hh*w[0,m];u1=y[1,m]+c_[i]*hh*w[1,m];u2=y[2,m]+c_[i]*hh*w[2,m]
                            for j in range(S):
                                q=hh*hh*A2_[i,j]; u0+=q*fy[j,0,m];u1+=q*fy[j,1,m];u2+=q*fy[j,2,m]
                            for d in range(3):
                                fy[i,d,m]=G[i,d,0]*u0+G[i,d,1]*u1+G[i,d,2]*u2+(B[i,d,m-6] if m>=6 else 0.)
                FY[k]=fy
                yn=y+hh*w; wn=w.copy()
                for j in range(S): yn+=hh*hh*b2_[j]*fy[j]; wn+=hh*b1_[j]*fy[j]
                y=yn; w=wn
            xx=x+hh*v; vv=v.copy()
            for j in range(S): xx+=hh*hh*b2_[j]*f[j]; vv+=hh*b1_[j]*f[j]
            x=xx; v=vv
_V=np.vander(1+c_,S,increasing=True); EXT=_V@L_
@nb.njit(cache=True)
def dense(t,t0,h,k0,X0,V0,F,x):
    k=int((t-t0)/h) if t==t else 0
    k=max(0,min(F.shape[0]-1,k))
    if k>=k0: th=(t-t0)/h-k; hh=h
    else: th=1-((t-t0)/h-k); hh=-h
    p=np.zeros(S); q=th*th
    for m in range(S): p[m]=q/((m+1)*(m+2)); q*=th
    for d in range(3):
        s=0.
        for j in range(S):
            a=0.
            for m in range(S): a+=L_[m,j]*p[m]
            s+=a*F[k,j,d]
        x[d]=X0[k,d]+th*hh*V0[k,d]+hh*hh*s
    return k,th,hh
@nb.njit(cache=True)
def densey(k,th,hh,Y0,W0,FY,Y):
    p=np.zeros(S); q=th*th
    for m in range(S): p[m]=q/((m+1)*(m+2)); q*=th
    Y[:]=Y0[k]+th*hh*W0[k]
    for j in range(S):
        a=0.
        for m in range(S): a+=L_[m,j]*p[m]
        Y+=hh*hh*a*FY[k,j]
@nb.njit(cache=True)
def predict(t,xg,xsun,t0,h,k0,X0,V0,F,x):
    """direction of the centre of mass from Gaia with light time and finite-distance solar deflection. returns u, distance, k, th, hh, heliocentric x"""
    tau=0.01
    for it in range(4):
        k,th,hh=dense(t-tau,t0,h,k0,X0,V0,F,x); d=x-xg; D=np.sqrt((d*d).sum()); tau=D/C
    u=d/D; o=xg-xsun; ro=np.sqrt((o*o).sum()); s=x-xsun; rs=np.sqrt((s*s).sum())
    e=o/ro; q=s/rs; uq=(u*q).sum(); eu=(e*u).sum(); qe=(q*e).sum()
    g=2*GMS/(C*C*ro)/(1+qe)
    u2=u+g*(uq*e-eu*q); u2/=np.sqrt((u2*u2).sum())
    return u2,D,k,th,hh,s,rs
@nb.njit(cache=True)
def observe(nt,ts,t,ra,de,pa,wr,ss,xg,xsun,t0,h,k0,X0,V0,F,Y0,W0,FY,dov,R,sig,P,geo,nused):
    """per transit: residual R (mas), sigma, partials P (nt,10) in mas per unit"""
    x=np.zeros(3); NC=P.shape[1]-1; Y=np.zeros((3,NC))
    for i in range(nt):
        a,b=ts[i],ts[i+1]; m=b-a; r=np.zeros(m); w=wr[a:b].copy(); jm=a+m//2
        for j in range(a,b):
            u,D,k,th,hh,s,rs=predict(t[j],xg[j],xsun[j],t0,h,k0,X0,V0,F,x)
            ca,sa,cd,sd=np.cos(ra[j]),np.sin(ra[j]),np.cos(de[j]),np.sin(de[j]); sp,cp=np.sin(pa[j]),np.cos(pa[j])
            al=np.array([-sa*sp-sd*ca*cp,ca*sp-sd*sa*cp,cd*cp])
            r[j-a]=((np.array([cd*ca,cd*sa,sd])-u)*al).sum()*MAS
            if j==jm:
                if dov:
                    densey(k,th,hh,Y0,W0,FY,Y)
                    for c in range(NC): P[i,c]=(al[0]*Y[0,c]+al[1]*Y[1,c]+al[2]*Y[2,c])/D*MAS
                # photocentre: unit = shift by 1 km toward the Sun projected on the sky, times sin(phase)-like geometry
                ps=-s/rs-u*((-s/rs)*u).sum(); P[i,NC]=(ps*al).sum()/D/E_AU*MAS
                cph=((-u)*(-s/rs)).sum(); geo[i,0]=t[j]; geo[i,1]=rs; geo[i,2]=D; geo[i,3]=np.arccos(min(1.,max(-1.,cph))); geo[i,4]=pa[j]; geo[i,5]=ra[j]; geo[i,6]=de[j]
        # robust transit mean
        med=np.median(r); 
        for j in range(m):
            if abs(r[j]-med)*np.sqrt(w[j])>5: w[j]=0
        sw=w.sum()
        if sw<=0: R[i]=med; sig[i]=1e9; nused[i]=0; continue
        R[i]=(w*r).sum()/sw; sig[i]=np.sqrt(1/sw+ss[a]**2); nused[i]=(w>0).sum()
E_AU=E.AU
