"""Density against size (model frozen in LOG.md 2026-12-29 15:55) and goal A, P/D types against C types (frozen 21:00). Opens the real densities: run it only after the twins returned zero.
dens_open.py test : same code on the sign-flip nulls with invented densities (q = 0.67 and 1); dens_open.py open : the real masses"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np,pandas as pd; from scipy.optimize import minimize; import dens_fit as F
GR=F.GR; X=['IRAS','AKARI','WISE','OCC','SHAPE']
def sub(rho,C,r,k): k=np.flatnonzero(k); return rho[k],C[np.ix_(k,k)],r.iloc[k]
def ml(rho,C,r,groups=GR,beta=True,own=False):
    """maximum likelihood: ln rho per group, scatter (one, or one per group), one slope"""
    g=np.array([groups.index(a) for a in r.grp]); L=np.log(r.D.values/100); s3=3*r.s.values; ng=len(groups); ns=ng if own else 1; I=np.arange(len(L))
    def nll(q):
        m=np.exp(q[g]+(q[ng+ns] if beta else 0)*L); s=np.exp(q[ng:ng+ns])[g if own else 0*g]; S=C.copy(); S[I,I]+=m*m*(s3**2+s*s); c=np.linalg.cholesky(S); y=np.linalg.solve(c,rho-m); return .5*y@y+np.log(np.diag(c)).sum()+.5*((q[ng:ng+ns]-np.log(.2))**2).sum()/4
    f=minimize(nll,np.r_[np.full(ng,np.log(1.7)),np.full(ns,np.log(.2)),np.zeros(int(beta))],method='BFGS',options=dict(gtol=1e-3)); f.e=np.sqrt(np.diag(f.hess_inv)); return f
def ratio(rho,C,r,beta=True):
    a,b,c=sub(rho,C,r,r.grp.isin(['C','P'])); f=ml(a,b,c,['C','P'],beta,True); q=f.x[1]-f.x[0]; V=f.hess_inv; e=np.sqrt(V[0,0]+V[1,1]-2*V[0,1]); return np.exp(f.x[0]),np.exp(f.x[0])*f.e[0],np.exp(f.x[1]),np.exp(f.x[1])*f.e[1],np.exp(q),np.exp(q)*e,(f.x[-1] if beta else 0)
def report(rho,C,r,tag):
    f=ml(rho,C,r); f0=ml(rho,C,r,beta=False); print(tag,'n',len(r),'beta %.3f +- %.3f'%(f.x[-1],f.e[-1]),'gain in 2 lnL over beta=0: %.1f'%(2*(f0.fun-f.fun)),'scatter %.2f'%np.exp(f.x[len(GR)]),'density at 100 km',{g:'%.2f+-%.2f'%(np.exp(v),np.exp(v)*e) for g,v,e in zip(GR,f.x,f.e)})
    x=ratio(rho,C,r); print('   goal A, all sizes: C %.2f+-%.2f  P/D %.2f+-%.2f  ratio %.3f+-%.3f'%x[:6])
    for a,b in ((60,100),(100,200),(60,200)): k=(r.D>=a)&(r.D<b); x=ratio(*sub(rho,C,r,k),beta=b==200 and a==60); print(f'   {a}-{b} km ({(k&(r.grp=="C")).sum()} C, {(k&(r.grp=="P")).sum()} P/D): C %.2f+-%.2f  P/D %.2f+-%.2f  ratio %.3f+-%.3f'%x[:6])
    return f
if __name__=='__main__':
    c=sys.argv[1]; k=sys.argv[2] if len(sys.argv)>2 else 'h'; r,x,C,f,z,i=F.data(k)
    if c=='test':
        rng=np.random.default_rng(9); L=np.log(r.D.values/100); g=np.array([GR.index(a) for a in r.grp])
        for q in (.67,1.):
            for be in (0.,.27):
                al=np.log([1.5,1.5*q,2.8,3.3]); O=[]
                for j in range(12): m=np.exp(al[g]+be*L); t=m*np.exp(rng.normal(0,.2,len(m))+3*r.s.values*rng.normal(size=len(m))-4.5*r.s.values**2); rho=t+z['null'][i,j]*f; w=ml(rho,C,r); y=ratio(rho,C,r); O.append((w.x[-1],w.e[-1],y[4],y[5]))
                O=np.array(O); print('true ratio %.2f beta %.2f: found ratio %.3f (scatter %.3f, formal %.3f), beta %.3f (scatter %.3f, formal %.3f)'%(q,be,O[:,2].mean(),O[:,2].std(),O[:,3].mean(),O[:,0].mean(),O[:,0].std(),O[:,1].mean()),flush=True)
    if c=='open':
        rho=(1+x)*f; e=np.sqrt(np.diag(C)); report(rho,C,r,'ALL '); q=pd.read_csv(F.D+'pd_list.csv').set_index('number' if 'number' in pd.read_csv(F.D+'pd_list.csv',nrows=1) else 'num')
        r.assign(rho=rho,e=e).to_csv(F.D+f'open_{k}.csv',float_format='%.4f')
        for a,b in ((40,80),(80,300)): report(*sub(rho,C,r,(r.D>=a)&(r.D<b)),f'D {a}-{b}')
        report(*sub(rho,C,r,r.s<.05),'diameter error < 5 %'); report(*sub(rho,C,r,e<.5),'mass error < 0.5 g/cm3')
        sp=q.index[q['taxonomy.technique']=='Spec']; report(*sub(rho,C,r,(r.grp!='P')|r.num.isin(sp)),'P/D from spectra only'); report(*sub(rho,C,r,(r.grp!='P')|r.cplx.isin(['D','Z'])),'D and Z only'); report(*sub(rho,C,r,(r.grp!='P')|(r.cplx=='P')),'P only')
        print(r.assign(rho=rho,e=e).query('num in (88,87,107,65,16,22,10,31,52,511,704,15,45)')[['D','grp','rho','e']].round(2).to_string())
