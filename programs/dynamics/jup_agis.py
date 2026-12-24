"""Goal J: how much of a real deviation the AGIS attitude would have taken up before publication. Artificial deviation (x = 1, main / flattening / position pattern) put into the CCD observations of the stars near the planet (one telescope);
the other telescope sees undisturbed stars in the same seconds. Attitude: cubic B-spline with knots every K s fitted to the primary stars; its mean over the 9 CCDs is subtracted, then the frozen fit is applied."""
import sys;sys.path[:0]=['programs/dynamics'];from jup_real import *;from scipy.interpolate import BSpline;from scipy.linalg import solve as ls
rng=np.random.default_rng(5);d=load();CC=(np.arange(9)-4)*4.86
def sim(g,pat,K,dens2,frac=1.):
    y=np.zeros(len(g));pas=g.pas.values;t0=g.jd.values*86400
    for a in np.split(np.arange(len(g)),np.flatnonzero(np.diff(pas))+1):
        if len(a)<40:y[a]=np.nan;continue
        t=t0[a]-t0[a[0]];T=t.max();n2=rng.poisson(dens2*(T+60)/60*.7);t2=rng.uniform(-30,T+30,n2);pr=rng.random(len(a))<frac;tt=np.r_[t[pr],t2];p=np.r_[pat[a][pr],np.zeros(n2)];w=1/np.r_[g.sig.values[a][pr],np.full(n2,.09)]**2
        kn=np.arange(-30-4*K,T+30+5*K,K)+rng.uniform(0,K);nb=len(kn)-4;A=np.zeros((nb,nb));v=np.zeros(nb);M=np.zeros((len(a),nb))
        for c in CC:
            B=BSpline.design_matrix(np.clip(tt+c,kn[3],kn[-4]-1e-6),kn,3).toarray();A+=(B.T*w)@B;v+=(B.T*w)@p;M+=BSpline.design_matrix(np.clip(t+c,kn[3],kn[-4]-1e-6),kn,3).toarray()/9
        y[a]=pat[a]-M@np.linalg.solve(A+1e-2*np.eye(nb),v)
    return y
if __name__=='__main__':
    for p,g in d.groupby('planet'):
        g=g[g.ac.abs()>30].sort_values(['pas','jd']);
        if p=='saturn':g=g[g.pas.isin(rng.choice(g.pas.unique(),150,replace=False))]
        m,q,l=g.main.values,g.quad.values,g.inst.values
        for K in(5,15,30):
            for dn in(300,2000):
                o=[]
                for j,pt in enumerate((m,l)):
                    g['s']=sim(g,pt,K,dn);h=g[np.isfinite(g.s)];x,*_=fit(h,[h.main.values,h.quad.values,h.inst.values],bmin=45,y='s');o.append(x[[0,2][j]])
                print(p,f'attitude knots {K} s, other telescope {dn} stars per square degree: recovered share of an artificial deviation: main {o[0]:.3f}, position {o[1]:.3f}',flush=True)
