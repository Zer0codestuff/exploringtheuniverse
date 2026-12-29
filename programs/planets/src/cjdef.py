"""How much of 5.40% against 2.08% is definition. Fit rate = A 10^(b [Fe/H]) M^g to the velocity survey star by star, predict it for the stars of the Gaia search."""
import sys; sys.path.insert(0,'programs/planets/src'); from cjcls import *; import os
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def data(P0,P1,m0,m1,M0,M1,sl=-.3,N=300):
    u=s[s.mass_c.between(M0,M1)&(s.logg_c>4)&s.fe_c.between(-1,.6)]; P=np.exp(rng.uniform(np.log(P0),np.log(P1),N)); mt=(m0**sl+rng.uniform(0,1,N)*(m1**sl-m0**sl))**(1/sl)
    c=np.array([comp(k,(u.mass_c[k]*(P/365.25)**2)**(1/3),mt).mean() for k in u.index]); d=p[p.hostname.isin(u.index)&p.per.between(P0,P1)&p.mass.between(m0,m1)]; y=u.index.isin(d.hostname).astype(int); return u.fe_c.values,u.mass_c.values,c,y
def fit(F,M,c,y,w=None):
    w=np.ones(len(y)) if w is None else w
    def nl(t): r=np.clip(np.exp(t[0]+np.log(10)*t[1]*F)*M**t[2]*c,1e-9,.95); return -(w*(y*np.log(r)+(1-y)*np.log(1-r))).sum()+t[2]**2/2/3**2*0
    return minimize(nl,[-3.3,1.5,1.],method='Nelder-Mead',options=dict(maxiter=4000)).x
def f_true(m0=1,m1=20,sl=-.3,n=600000):
    m=(.2**sl+rng.uniform(0,1,n)*(80**sl-.2**sl))**(1/sl); a=m*np.sqrt(1-rng.uniform(0,1,n)**2); return ((m>m0)&(m<m1)).sum()/((a>m0)&(a<m1)).sum()
if __name__=='__main__':
    b=pd.read_parquet('programs/planets/out/fgk_b.parquet',columns=['sid','S','rms1','se','n','M','lfv']); b=b[b.S.notna()&(b.rms1<2.2*b.se)&(b.n>=22)].drop_duplicates('sid'); G=b.M.values; ft=f_true(); print('usable stars',len(b),'mean mass',G.mean().round(3),'| true / minimum mass count ratio %.3f'%ft)
    f='data/planets/cj/mh_gaia.parquet'; H=None
    if os.path.exists(f): h=pd.read_parquet(f).set_index('source_id').fe; H=b.sid.map(h).values; print('metals known for',np.isfinite(H).sum(),'mean',np.nanmean(H).round(3))
    for lab,B in (('box 365 to 3000 d, 1 to 20 M_J',(365.25,3000,1,20)),('wide box 100 to 4000 d, 0.5 to 20 (for the slopes)',(100,4000,.5,20))):
        F,M,c,y=data(*B,.63,1.14); t=fit(F,M,c,y); T=[]
        for _ in range(150): i=rng.integers(0,len(y),len(y)); T.append(fit(F[i],M[i],c[i],y[i]))
        T=np.array(T); print(f'{lab}: hosts {y.sum()} of {len(y)}; metal slope {t[1]:.2f} +- {T[:,1].std():.2f}, mass slope {t[2]:.2f} +- {T[:,2].std():.2f}; mean metals {F.mean():.3f}, mean mass {M.mean():.3f}')
        if B[0]>200: rate0=y.sum()/c.sum(); T0=T
        # prediction for the Gaia stars, slopes from this fit, level from the box itself
        F1,M1,c1,y1=(F,M,c,y) if B[0]>200 else (F0,M0,c0,y0)
        if B[0]>200: F0,M0,c0,y0=F,M,c,y
        for nm,fe in [('assumed mean -0.05, scatter 0.2',-.05+.2*rng.normal(size=len(G))),('assumed mean -0.10, scatter 0.2',-.10+.2*rng.normal(size=len(G)))]+([('measured',np.where(np.isfinite(H),H,np.nanmean(H)))] if H is not None else []):
            fe=np.clip(fe,-1,.45); R=[]
            for q in T:
                g=lambda F_,M_:10**(q[1]*F_)*M_**q[2]; i=rng.integers(0,len(y1),len(y1)); A=y1[i].sum()/(c1[i]*g(F1[i],M1[i])).sum(); R.append(A*g(fe,G).mean()*ft)
            print(f'   velocity rate for our stars, true mass, metals {nm}: {100*np.median(R):.2f}% [{100*np.quantile(R,.16):.2f}, {100*np.quantile(R,.84):.2f}]; plain {100*rate0:.2f}%')
