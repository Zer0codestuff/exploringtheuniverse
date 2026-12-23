"""Best orbit of one track (or several linked): six free elements, two-body, light time; starts from the best nodes of the ranging. unk_fit.py ID [ID,ID ...]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_orb as U,unk_match as M; from scipy.optimize import least_squares; D=U.D
def load(ids,f='type5'): o=pd.read_parquet(D+f+'.parquet'); return o[o.source_id.isin(ids)].dropna(subset=['ra','dec']).sort_values('epoch')
def refine(g,starts=6,sac=.6,Y0=None,t0=None):
    t,G,u,al,ac=U.prep(g); sal=U.salof(g)
    if Y0 is None:
        rho=np.geomspace(.03,6,90); d,t0,_=U.fit(g,rho=rho,rd=np.linspace(-.022,.022,89),sal=sal,sac=sac); d=d[np.isfinite(d.chi2)&(d.e<1.2)].sort_values('chi2'); Y0=[]; 
        for _,r in d.iterrows():
            if all(abs(np.log(r.rho/x[0]))>.15 for x in Y0): Y0.append((r.rho,r[[f'y{k}' for k in range(6)]].values.astype(float)))
            if len(Y0)>=starts: break
        Y0=[y for _,y in Y0]
    S=np.array([1,1,1,.01,.01,.01])
    def f(p): d=U.pred((p*S)[None].astype(float),t,t0,G)[0]-u; return np.r_[(d*al).sum(1)*U.AS/sal,(d*ac).sum(1)*U.AS/sac]
    B=None
    for y in Y0:
        try: s=least_squares(f,y/S,x_scale=1e-5,method='trf',diff_step=1e-7,xtol=1e-15,ftol=1e-12,gtol=1e-15,max_nfev=200)
        except Exception as ex: continue
        if B is None or s.cost<B.cost: B=s
    J=B.jac; C=np.linalg.pinv(J.T@J,rcond=1e-18)*np.outer(S,S); Y=B.x*S; r=f(B.x); return dict(Y=Y,C=C,t0=t0,chi2=2*B.cost,dof=len(r)-6,ral=r[:len(t)]*sal*1e3,rac=r[len(t):]*sac,t=t)
def show(o,n=4000):
    e=U.elem(o['Y'][None]).iloc[0]; rg=np.random.default_rng(1); s=U.elem(rg.multivariate_normal(o['Y'],o['C'],n,method='svd')); s=s[(s.e<1)]; q=lambda c:'%s %.4f [%.4f %.4f]'%(c,e[c],*np.percentile(s[c],[16,84])); print('  chi2 %.1f dof %d | '%(o['chi2'],o['dof']),', '.join(q(c) for c in ('a','e','i','q','r')),'| rms along %.1f mas'%np.sqrt(np.mean(o['ral']**2)))
if __name__=='__main__':
    for a in sys.argv[1:]:
        ids=[int(x) for x in a.split(',')]; g=load(ids); o=refine(g); print(ids,'transits',g.transit_id.nunique(),'span %.2f'%np.ptp(o['t'])); show(o)
        k=pd.DataFrame(dict(tr=g.transit_id.values,t=o['t'],r=o['ral'],ac=o['rac'],g=g.g_mag.values)).groupby('tr').agg(t=('t','mean'),r=('r','mean'),sd=('r','std'),ac=('ac','mean'),n=('r','size'),g=('g','mean')); 
        if '-v' in sys.argv: pass
        if len(k)>8: print(k.round(2).to_string(index=False))
