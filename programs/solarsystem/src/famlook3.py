"""Family clocks, final statistic (LOG.md, rule for the untouched bins): family slope minus held-out background slope, errors from resampling whole families; injection of known drifts.
Usage: famlook3.py inject first|all   or   famlook3.py look first|second|all"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); import famclock as F,famlook as L,famsys as S
from scipy.optimize import minimize
MD='+ node, perihelion'; NB=5000
def sample(which):
    m=F.table(); al=sorted(m.bin.unique()); sel={'first':L.FIRST,'second':[b for b in al if b not in L.FIRST],'all':al}[which]; a=S.allc(sel).reset_index(drop=True); m=m[m.bin.isin(sel)][['num','x','exp','T','sd']].merge(a,on='num'); return sel,a,m
def parts(y,x,w,g,fam):
    """slope numerator and information per family (each family keeps its own constants)"""
    W=np.bincount(g,w); xc=x-(np.bincount(g,w*x)/W)[g]; f=pd.factorize(fam)[0]; return np.bincount(f,w*xc*y),np.bincount(f,w*xc*xc)
class Stat:
    """everything that does not depend on the A2 values is prepared once"""
    def __init__(s,a,m):
        s.a=a; s.b=a[a.famn.isna()]; s.ib=s.b.index.values; s.X=S.design(a,MD); s.w=1/a.s.values**2; s.im=a.reset_index().set_index('num')['index'][m.num].values; s.m=m; rng=np.random.default_rng(7); s.half=rng.random(len(s.ib))<.5
        s.g=L.halves(m,2); s.wm=(1/m.sd**2).values; s.kb=S.kap(s.b.assign(ii=s.ib),True); s.gb=L.halves(s.kb,2); s.wb=(1/(s.kb.s*s.kb.q)**2).values
        s.XM=s.X[s.im]; s.XK=s.X[s.kb.ii.values]; h=np.zeros(len(a),bool); h[s.ib[s.half]]=True; s.hk=h[s.kb.ii.values]; f=lambda i:np.linalg.inv((s.X[i]*s.w[i][:,None]).T@s.X[i]+1e-3*np.eye(s.X.shape[1]))@(s.X[i]*s.w[i][:,None]).T
        s.F=(f(s.ib),f(s.ib[s.half]),f(s.ib[~s.half]))
    def __call__(s,A):
        """A: A2 of all asteroids in order of a. Returns per-family (n,I), per-region background (n,I)"""
        p,p1,p2=s.F[0]@A[s.ib],s.F[1]@A[s.ib[s.half]],s.F[2]@A[s.ib[~s.half]]; y=(A[s.im]-s.XM@p)*s.m.q.values; k=s.kb.ii.values; r=(A[k]-np.where(s.hk,s.XK@p2,s.XK@p1))*s.kb.q.values
        return parts(y,s.m.exp.values,s.wm,s.g,s.m.famn),parts(r,s.kb.exp.values,s.wb,s.gb,s.kb.famn)
def val(u): return u[0].sum()/u[1].sum()
def boot(u,rng): j=rng.integers(len(u[0]),size=(NB,len(u[0]))); return (u[0][j].sum(1)/u[1][j].sum(1)).std()
def tau(u):
    k=u[0]/u[1]; e2=1/u[1]; f=lambda p:.5*(np.log(e2+p[1]**2)+(k-p[0])**2/(e2+p[1]**2)).sum(); r=minimize(f,[val(u),.3],method='Nelder-Mead'); t=abs(r.x[1]); return r.x[0],1/np.sqrt((1/(e2+t*t)).sum()),t
def report(st,A,rng):
    u,b=st(A); k,kb=val(u),val(b); ef=max(boot(u,rng),1/np.sqrt(u[1].sum())); eb=max(boot(b,rng),1/np.sqrt(b[1].sum())); e=np.hypot(ef,eb); return k,ef,kb,eb,k-kb,e,u
def cosg(a,rng):
    """cos of the obliquity for every asteroid: DR4 axis, else that of a donor with a DR4 axis at a similar place (family: nearest x; background: nearest a and size in the zone)"""
    ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); t=a[['num','ap','D','famn']].join(ph[['i','node']],on='num'); c=F.spins(t).cg.values; out=c.copy(); from scipy.spatial import cKDTree
    key=a.famn.fillna(-1).values
    for f in np.unique(key):
        i=np.flatnonzero(key==f); ac=ph.ap.get(f) if f>0 else 0.; q=np.c_[(a.ap.values[i]-ac)*np.minimum(a.D.values[i],1e3)*20,np.log(a.D.values[i])*.3] if f>0 else np.c_[a.ap.values[i]/.02,np.log(a.D.values[i])/.3]; ok=np.isfinite(c[i])&np.isfinite(q).all(1); nk=~np.isfinite(c[i])
        if ok.sum()<20: out[i[nk]]=0; continue
        T=cKDTree(q[ok]); _,j=T.query(np.nan_to_num(q[nk]),k=min(10,int(ok.sum()))); out[i[nk]]=c[i[ok]][j[np.arange(len(j)),rng.integers(j.shape[1],size=len(j))]] if nk.any() else []
    return np.nan_to_num(out),np.isfinite(c).mean()
if __name__=='__main__':
    mode,which=sys.argv[1:3]; sel,a,m=sample(which); st=Stat(a,m); rng=np.random.default_rng(11); print(mode,which,sel,'members',len(m),'background in the boxes',len(st.kb))
    if mode=='inject':
        K={**F.AGE,**F.EXTRA}; k0=np.array([K[f][2] if f in K else (3.6 if ap<2.7 else 5.7) for f,ap in zip(a.famn.fillna(-1),a.ap)]); fr={}
        for lab,halo in (('members only',False),('members and background',True)):
            c,cov=cosg(a,rng); sig=c*k0*1e-4/a.D.values/a.q.values/.8                               # /0.8: 10 percent wrong senses in the DR4 axes
            if not halo: sig=np.where(a.famn.notna(),sig,0)
            u,b=st(sig); print('%-24s signal alone, published drift x 1: family slope %.3f, background %.3f, difference %.3f (without the 0.8 correction %.3f)'%(lab,val(u),val(b),val(u)-val(b),.8*(val(u)-val(b)))); n=(a.n_A2.fillna(0)*a.s).values
            for f in (0,.5,1):
                R=[]
                for _ in range(200):
                    v=st(n*rng.choice([-1,1],len(n))+f*sig); R.append((val(v[0]),val(v[1])))
                R=np.array(R); d=R[:,0]-R[:,1]; print('   injected %.1f: family %.3f, background %.3f, difference %.3f, scatter %.3f'%(f,*R.mean(0),d.mean(),d.std()))
        print('fraction with own DR4 axis %.2f'%cov)
    else:
        k,ef,kb,eb,d,e,u=report(st,a.A2s.values,rng); print('family %.3f +- %.3f  background %.3f +- %.3f  DIFFERENCE %.3f +- %.3f = %.2f sigma (errors from resampling families)'%(k,ef,kb,eb,d,e,d/e)); print('fitted scatter between families: mean %.3f +- %.3f, tau %.2f'%tau(u)); q=u[0]/u[1]; print('chi2 %.1f for %d'%(((q-k)**2*u[1]).sum(),len(q)-1))
