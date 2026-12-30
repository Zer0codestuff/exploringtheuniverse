"""Moon search in the published along-scan residuals of one asteroid over the whole Gaia mission.
Model: light centre on an ellipse fixed in space, r(t) = A cos(wt) + B sin(wt) (A, B free vectors in km, 6 linear terms), light time removed, seen at the distance of the asteroid along the scan.
Noise: random error + jitter per transit, common offset per cluster of transits (gaps < 2 d), both by maximum likelihood on the data themselves. Null: standardized residuals exchanged between whole visits (visit = transits < 3 h apart)."""
import numpy as np,numba as nb
from scipy.optimize import minimize
KM=206264806.247/149597870.7; CD=.0057755183   # mas per km at 1 au; light time in d per au
def prep(t,r,e,ra,de,pa,D):
    """t in d, r and e in mas, angles in rad, D in au"""
    a=np.sin(pa)[:,None]*np.c_[-np.sin(ra),np.cos(ra),0*ra]+np.cos(pa)[:,None]*np.c_[-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)]
    return dict(t=t-CD*D,r=r,e=e,a=a*(KM/D)[:,None],D=D)
def groups(t,gap): return np.r_[0,np.cumsum(np.diff(t)>gap)]
def noise(o):
    """jitter and cluster offset (mas) by maximum likelihood; one overall mean"""
    r,e,g=o['r'],o['e'],o['g']; ng=g[-1]+1
    def f(q):
        j2,s2=np.exp(q); w=1/(e*e+j2); W=np.bincount(g,w,ng); m=np.bincount(g,w*r,ng); return .5*((w*r*r).sum()-(m*m*s2/(1+s2*W)).sum()-np.log(w).sum()+np.log(1+s2*W).sum())+.01*(q[0]+q[1]>6)
    b=min((minimize(f,np.log(np.array(x)**2),method='Nelder-Mead',options=dict(xatol=.05,fatol=.02),bounds=[(-12,8)]*2) for x in((.1,.1),(.4,.3))),key=lambda s:s.fun); o['j'],o['s']=np.sqrt(np.exp(b.x)); return o
def white(o,Y):
    """whiten the rows of Y with random error + jitter + cluster offset"""
    w=1/np.sqrt(o['e']**2+o['j']**2); Y=Y*w[:,None]; g=o['g']; ng=g[-1]+1; W=np.bincount(g,w*w,ng); U=np.zeros((ng,Y.shape[1])); np.add.at(U,g,w[:,None]*Y); k=(1-1/np.sqrt(1+o['s']**2*W))/W; return Y-(k[:,None]*U)[g]*w[:,None]
@nb.njit(cache=True,fastmath=True)
def _scan(f,t,a,w,g,ng,k,R):
    """largest chi2 gain of the 6 terms at each frequency for every column of R (already whitened, first column real)"""
    n,m=R.shape; out=np.zeros((len(f),m),np.float32); C=np.zeros((n,6)); U=np.zeros((ng,6)); N=np.zeros((6,6)); h=np.zeros((6,m))
    for q in range(len(f)):
        U[:]=0
        for i in range(n):
            x=2*np.pi*f[q]*t[i]; c=np.cos(x); s=np.sin(x)
            for j in range(3): C[i,j]=a[i,j]*c*w[i]; C[i,3+j]=a[i,j]*s*w[i]
            for j in range(6): U[g[i],j]+=w[i]*C[i,j]
        for i in range(n):
            for j in range(6): C[i,j]-=k[g[i]]*U[g[i],j]*w[i]
        N[:]=0; h[:]=0
        for i in range(n):
            for j in range(6):
                v=C[i,j]
                for l in range(j+1): N[j,l]+=v*C[i,l]
                for l in range(m): h[j,l]+=v*R[i,l]
        tr=0.
        for j in range(6): tr+=N[j,j]
        # Cholesky with a very small ridge, forward substitution
        for j in range(6):
            N[j,j]+=1e-7*tr
            for l in range(j+1):
                x=N[j,l]
                for p in range(l): x-=N[j,p]*N[l,p]
                N[j,l]=np.sqrt(max(x,1e-12*tr)) if l==j else x/N[l,l]
        for j in range(6):
            for p in range(j):
                v=N[j,p]
                for l in range(m): h[j,l]-=v*h[p,l]
            v=1/N[j,j]
            for l in range(m): h[j,l]*=v; out[q,l]+=h[j,l]**2
    return out
def grid(o,pmin=6.,pmax=250.,over=4.):
    T=np.ptp(o['t']); d=1/(over*T); return np.arange(24/pmax,24/pmin,d)     # per day
def perms(o,n,rng):
    """columns: real, then n null series with whole visits exchanged (visits of the same number of transits)"""
    z=white(o,o['r'][:,None])[:,0]; v=groups(o['t'],.125); nv=np.bincount(v); st=np.r_[0,np.cumsum(nv)]; Z=np.empty((len(z),n+1)); Z[:,0]=z
    for q in range(1,n+1):
        for L in np.unique(nv):
            i=np.flatnonzero(nv==L); p=rng.permutation(i)
            for x in range(L): Z[st[i]+x,q]=z[st[p]+x]
        Z[:,q]*=np.where(rng.random(len(nv))<.5,-1,1)[v]
    return Z
def run(o,n=100,rng=None,f=None,fit=True):
    """returns frequencies (1/d) and chi2 gains [real, null...]"""
    o['g']=groups(o['t'],2.); 
    if fit: noise(o)
    w=1/np.sqrt(o['e']**2+o['j']**2); ng=o['g'][-1]+1; W=np.bincount(o['g'],w*w,ng); k=(1-1/np.sqrt(1+o['s']**2*W))/W; f=grid(o) if f is None else f; return f,_scan(f,o['t'],o['a'],w,o['g'],ng,k,perms(o,n,rng or np.random.default_rng(1)))
def orbit(o,f):
    """best ellipse at one frequency: A, B (km), semi-axes"""
    x=2*np.pi*f*o['t']; C=np.c_[o['a']*np.cos(x)[:,None],o['a']*np.sin(x)[:,None]]; q=np.linalg.lstsq(white(o,C),white(o,o['r'][:,None])[:,0],rcond=1e-6)[0]; return q[:3],q[3:],np.linalg.svd(np.c_[q[:3],q[3:]],compute_uv=False)
def plant(o,P,amp,rng):
    """add a circular orbit of amp (km) with period P (h) and random plane"""
    n=rng.normal(size=3); n/=np.linalg.norm(n); u=np.cross(n,rng.normal(size=3)); u/=np.linalg.norm(u); v=np.cross(n,u); x=2*np.pi*24/P*o['t']+rng.uniform(0,2*np.pi); p=dict(o); p['r']=o['r']+amp*((o['a']@u)*np.cos(x)+(o['a']@v)*np.sin(x)); return p
# ---------- circular orbits: one amplitude, one phase, pole on a grid over the whole sphere (both senses of motion)
def poles(n=200):
    i=np.arange(n)+.5; z=1-2*i/n; p=np.pi*(1+5**.5)*i; N=np.c_[np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]; L=np.zeros((n,6,2))
    for k,m in enumerate(N): u=np.cross(m,[0,0,1.] if abs(m[2])<.9 else [1.,0,0]); u/=np.linalg.norm(u); v=np.cross(m,u); L[k,:3,0]=u; L[k,3:,0]=v; L[k,:3,1]=v; L[k,3:,1]=-u
    return N,L
PN,PL=poles()
@nb.njit(cache=True,fastmath=True)
def _circ(f,t,a,w,g,ng,k,R,L):
    """largest chi2 gain of a circular orbit over all poles, at each frequency and for every column of R; and the index of the pole"""
    n,m=R.shape; out=np.zeros((len(f),m),np.float32); ip=np.zeros((len(f),m),np.int16); C=np.zeros((n,6)); U=np.zeros((ng,6)); N=np.zeros((6,6)); h=np.zeros((6,m)); x1=np.zeros(m); x2=np.zeros(m)
    for q in range(len(f)):
        U[:]=0
        for i in range(n):
            x=2*np.pi*f[q]*t[i]; c=np.cos(x)*w[i]; s=np.sin(x)*w[i]
            for j in range(3): C[i,j]=a[i,j]*c; C[i,3+j]=a[i,j]*s
            for j in range(6): U[g[i],j]+=w[i]*C[i,j]
        for i in range(n):
            for j in range(6): C[i,j]-=k[g[i]]*U[g[i],j]*w[i]
        N[:]=0; h[:]=0
        for i in range(n):
            for j in range(6):
                v=C[i,j]
                for l in range(6): N[j,l]+=v*C[i,l]
                for l in range(m): h[j,l]+=v*R[i,l]
        for p in range(len(L)):
            A=0.;B=0.;D=0.; x1[:]=0; x2[:]=0
            for j in range(6):
                u=L[p,j,0]; v=L[p,j,1]; s1=0.; s2=0.
                for l in range(6): s1+=N[j,l]*L[p,l,0]; s2+=N[j,l]*L[p,l,1]
                A+=u*s1; B+=u*s2; D+=v*s2
                for l in range(m): x1[l]+=u*h[j,l]; x2[l]+=v*h[j,l]
            d=1/(A*D-B*B+1e-9*(A+D)**2)
            for l in range(m):
                y=(D*x1[l]*x1[l]-2*B*x1[l]*x2[l]+A*x2[l]*x2[l])*d
                if y>out[q,l]: out[q,l]=y; ip[q,l]=p
    return out,ip
@nb.njit(cache=True)
def _lnl(r,C,e,g,ng,j2,s2):
    """-2 lnL (marginal over cluster offsets) of the residual after the best 2-term fit (C: n x 2, or no terms if C has no column)"""
    n=len(r); W=np.zeros(ng); q=C.shape[1]; M=np.zeros((ng,q+1)); N=np.zeros((q+1,q+1)); ld=0.; Y=np.zeros(q+1)
    for i in range(n):
        w=1/(e[i]**2+j2); ld-=np.log(w); W[g[i]]+=w; Y[0]=r[i]
        for a in range(q): Y[a+1]=C[i,a]
        for a in range(q+1):
            M[g[i],a]+=w*Y[a]
            for b in range(q+1): N[a,b]+=w*Y[a]*Y[b]
    for c in range(ng):
        z=s2/(1+s2*W[c]); ld+=np.log(1+s2*W[c])
        for a in range(q+1):
            for b in range(q+1): N[a,b]-=z*M[c,a]*M[c,b]
    x=N[0,0]
    if q==2: d=N[1,1]*N[2,2]-N[1,2]**2+1e-12*(N[1,1]+N[2,2])**2; x-=(N[2,2]*N[0,1]**2-2*N[1,2]*N[0,1]*N[0,2]+N[1,1]*N[0,2]**2)/d
    return x+ld
@nb.njit(cache=True)
def _best(r,C,e,g,ng,J):
    """minimum of -2 lnL over jitter and offset on a logarithmic grid J, refined once by parabolas"""
    b=1e300; x=y=0
    for i in range(len(J)):
        for j in range(len(J)):
            v=_lnl(r,C,e,g,ng,J[i],J[j])
            if v<b: b=v; x=i; y=j
    s=J[1]/J[0]; a0=J[x]; b0=J[y]
    for h in (s**.5,s**.25,s**.125):
        for u in (1/h,1.,h):
            for v in (1/h,1.,h):
                z=_lnl(r,C,e,g,ng,a0*u,b0*v)
                if z<b: b=z; x_=a0*u; y_=b0*v; a0=x_; b0=y_
    return b
JG=np.geomspace(1e-4,30,15)
def lr(o,f,Y,top=25,G=None,I=None):
    """likelihood ratio of a circular orbit with the noise fitted anew with and without the orbit, at the highest separate peaks of every series. Y: raw residual series (mas), G, I: output of _circ. Returns gain, frequency, pole index per series"""
    ng=o['g'][-1]+1; out=[]; df=3/np.ptp(o['t'])
    for c in range(Y.shape[1]):
        r=Y[:,c]; b0=_best(r,np.zeros((len(r),0)),o['e'],o['g'],ng,JG); x=G[:,c]; pk=np.flatnonzero((x>=np.r_[x[1:],0])&(x>=np.r_[0,x[:-1]])); pk=pk[np.argsort(-x[pk])][:top]; B=(-1e9,0,0)
        for q in pk:
            p=I[q,c]; w=2*np.pi*f[q]*o['t']; X=np.c_[o['a']*np.cos(w)[:,None],o['a']*np.sin(w)[:,None]]@PL[p]; v=b0-_best(r,X,o['e'],o['g'],ng,JG)
            if v>B[0]: B=(v,f[q],p)
        out.append(B)
    return np.array(out)
def nulls(o,n,rng):
    """raw series: real, then n with whole visits exchanged. The standardized residuals (random error + jitter; offsets stay inside) of a visit move with it"""
    s=np.sqrt(o['e']**2+o['j']**2); z=o['r']/s; v=groups(o['t'],.125); nv=np.bincount(v); st=np.r_[0,np.cumsum(nv)]; c=o['g'][st[:-1]]; Z=np.empty((len(z),n+1)); Z[:,0]=o['r']
    zz=white(o,o['r'][:,None])[:,0]                  # white part; new offsets are drawn for the clusters
    for q in range(1,n+1):
        y=np.empty(len(z))
        for L in np.unique(nv):
            i=np.flatnonzero(nv==L); p=rng.permutation(i)
            for x in range(L): y[st[i]+x]=zz[st[p]+x]
        y*=np.where(rng.random(len(nv))<.5,-1,1)[v]; Z[:,q]=y*s+o['s']*rng.normal(size=o['g'][-1]+1)[o['g']]
    return Z
def circ(o,n=60,rng=None,f=None,top=25):
    """full test: scan with circular orbits, then the likelihood ratio at the best peaks. Returns array (gain, frequency, pole) for the real series and n nulls, all treated alike"""
    o['g']=groups(o['t'],2.); noise(o); rng=rng or np.random.default_rng(1); Y=nulls(o,n,rng); w=1/np.sqrt(o['e']**2+o['j']**2); W=np.bincount(o['g'],w*w); k=(1-1/np.sqrt(1+o['s']**2*W))/W; f=grid(o) if f is None else f
    G,I=_circ(f,o['t'],o['a'],w,o['g'],len(W),k,white(o,Y),PL); return lr(o,f,Y,top,G,I),f,G
def amp(o,f,p):
    """amplitude in km of the circular orbit with frequency f (1/d) and pole index p"""
    w=2*np.pi*f*o['t']; X=np.c_[o['a']*np.cos(w)[:,None],o['a']*np.sin(w)[:,None]]@PL[p]; return np.hypot(*np.linalg.lstsq(white(o,X),white(o,o['r'][:,None])[:,0],rcond=None)[0])
