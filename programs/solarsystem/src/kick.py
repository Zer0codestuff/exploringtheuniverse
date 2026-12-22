"""Impulse scan: for every gap between visits fit an instantaneous velocity change (radial, transverse, normal), with the orbit, photocentre
and perturber masses (priors) free. Units of kicks: 1e-6 m/s."""
import numpy as np, numba as nb
import ephem as E
GMS=E.GMS; U=E.AU*1e3/86400
@nb.njit(cache=True)
def kep(x,v,dt):
    r0=np.sqrt((x*x).sum()); v2=(v*v).sum(); mu=GMS; sm=np.sqrt(mu); al=2/r0-v2/mu; s=sm*al*dt; rv=(x*v).sum()/sm
    Cz=0.;Sz=0.
    for _ in range(60):
        z=al*s*s
        if z>1e-6: q=np.sqrt(z); Cz=(1-np.cos(q))/z; Sz=(q-np.sin(q))/(z*q)
        elif z<-1e-6: q=np.sqrt(-z); Cz=(np.cosh(q)-1)/(-z); Sz=(np.sinh(q)-q)/(-z*q)
        else: Cz=.5-z/24; Sz=1/6-z/120
        F=rv*s*s*Cz+(1-al*r0)*s**3*Sz+r0*s-sm*dt; dF=rv*s*(1-z*Sz)+(1-al*r0)*s*s*Cz+r0; ds=F/dF; s-=ds
        if abs(ds)<1e-12: break
    f=1-s*s/r0*Cz; g=dt-s**3*Sz/sm; X=f*x+g*v; r=np.sqrt((X*X).sum())
    return X,sm/(r*r0)*(al*s**3*Sz-s)*x+(1-s*s/r*Cz)*v
@nb.njit(cache=True)
def kickmat(x,v,dt):
    """dq0 (6,3): change of the epoch state equivalent, after the kick, to RTN velocity kicks of 1e-6 m/s at time dt from the epoch"""
    xk,vk=kep(x,v,dt); M=np.zeros((6,6)); ex=1e-5; ev=1e-7
    for j in range(6):
        a=xk.copy();b=vk.copy();c=xk.copy();d=vk.copy()
        if j<3: a[j]+=ex;c[j]-=ex;e=ex
        else: b[j-3]+=ev;d[j-3]-=ev;e=ev
        p,q=kep(a,b,-dt); p2,q2=kep(c,d,-dt)
        for i in range(3): M[i,j]=(p[i]-p2[i])/(2*e); M[3+i,j]=(q[i]-q2[i])/(2*e)
    R=xk/np.sqrt((xk*xk).sum()); h=np.array([xk[1]*vk[2]-xk[2]*vk[1],xk[2]*vk[0]-xk[0]*vk[2],xk[0]*vk[1]-xk[1]*vk[0]]); N=h/np.sqrt((h*h).sum()); T=np.array([N[1]*R[2]-N[2]*R[1],N[2]*R[0]-N[0]*R[2],N[0]*R[1]-N[1]*R[0]])
    B=np.zeros((3,3)); B[:,0]=R;B[:,1]=T;B[:,2]=N
    return M[:,3:]@B*(1e-6/U)
@nb.njit(cache=True)
def white(A,r):
    """modified Gram-Schmidt (twice): orthonormal basis Q of columns of A and residual of r"""
    n,k=A.shape; Q=A.copy(); m=0
    for j in range(k):
        v=Q[:,j].copy(); n0=np.sqrt((v*v).sum())
        if n0==0: continue
        for _ in range(2):
            for i in range(m): v-=(Q[:,i]*v).sum()*Q[:,i]
        nn=np.sqrt((v*v).sum())
        if nn>1e-9*n0: Q[:,m]=v/nn; m+=1
    Q=Q[:,:m]
    for _ in range(2): 
        for i in range(m): r=r-(Q[:,i]*r).sum()*Q[:,i]
    return Q,r
@nb.njit(cache=True)
def scan(t,z,A,Ps,x,v,tg,gap,npr,hel):
    """t: transit times (sorted), z: R/sigma, A: base design/sigma incl. npr prior rows at the end (z has them too), Ps: state partials/sigma (nt,6).
    Returns base chi2 and for every gap: time, dchi2 for T only, dchi2 for RTN, solution(3), sigma of T"""
    n=len(t); Q,r=white(A,z); c0=(r*r).sum(); idx=np.flatnonzero(np.diff(t)>gap); out=np.zeros((len(idx),9)); N=len(z); rows=0
    for a in range(len(idx)):
        i=idx[a]
        if i<2 or n-i-1<3: continue
        tk=.5*(t[i]+t[i+1]); D=kickmat(x,v,tk-tg); C=np.zeros((N,3))
        for k in range(i+1,n):
            for c in range(3):
                s=0.
                for j in range(6): s+=Ps[k,j]*D[j,c]
                C[k,c]=s
        for c in range(3):
            w=C[:,c].copy()
            for _ in range(2):
                for q in range(Q.shape[1]): w-=(Q[:,q]*w).sum()*Q[:,q]
            C[:,c]=w
        G=C.T@C; b=C.T@r
        for c in range(3): G[c,c]*=1+1e-9
        if G[1,1]<=0 or G[0,0]<=0 or G[2,2]<=0: continue
        out[rows,0]=tk; out[rows,1]=b[1]*b[1]/G[1,1]; out[rows,8]=b[1]/G[1,1]; out[rows,7]=1/np.sqrt(G[1,1])
        d=np.sqrt(np.diag(G)); q=np.linalg.solve(G/np.outer(d,d),b/d)/d; out[rows,2]=(q*b).sum(); out[rows,3:6]=q; out[rows,6]=i; rows+=1
    return c0,out[:rows]
def design(R,sg,P,ph0,sph,mp=None,ms=None):
    """returns z, A with prior rows; P columns: 0-5 state, last = photocentre. mp: mass columns (nt,k), ms: prior sigma of relative mass"""
    S=np.r_[np.full(3,1e-7),np.full(3,1e-9)]; A=np.c_[P[:,:6]*S,P[:,-1]]/sg[:,None]; z=R/sg; k=0 if mp is None else mp.shape[1]
    if k: A=np.c_[A,mp/sg[:,None]]
    B=np.zeros((1+k,7+k)); B[0,6]=1/sph; 
    for j in range(k): B[1+j,7+j]=1/ms[j]
    return np.r_[z,ph0/sph,np.zeros(k)],np.r_[A,B]
