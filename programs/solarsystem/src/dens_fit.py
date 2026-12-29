"""Density against size, step 4: the frozen model of LOG.md (2026-12-29 15:55). m_i = rho_i V_i, ln rho = alpha(group) + beta ln(D/100), scatter s; masses with full covariance.
dens_fit.py twins | flips | inject | open"""
import sys; import numpy as np,pandas as pd; from scipy.optimize import minimize
D='data/solarsystem/dens/'; G=6.6743e-20; AU=149597870.7; U=AU**3/86400**2/G; TW=10**7; GR=['C','P','S','M']
def data(k='g',dia=None):
    z=np.load(f'{D}sol_{k}.npz'); r=pd.read_csv(D+'diam.csv').set_index('num')
    if dia: r['lnD']=r[dia].mean(axis=1); r['D']=np.exp(r.lnD); r=r[r.lnD.notna()]; r['s']=np.maximum(r.s,.065/np.sqrt(len(dia)))
    r=r[r.grp.isin(GR)&~r.index.isin([1,2,4])]; i=np.array([j for j,a in enumerate(z['keep']) if (a>=TW)==(k=='m') and a%TW in r.index]); r=r.loc[z['keep'][i]%TW]; V=np.pi/6*r.D.values**3*1e-6*np.exp(4.5*r.s.values**2)   # 1e18 cm3, so that mass (1e18 g=1e15 kg)
    M0=z['gm'][i]*U/1e15; f=M0/V; return r.assign(M0=M0,V=V,num=r.index),z['x'][i],z['C'][np.ix_(i,i)]*np.outer(f,f),f,z,i   # f: density of the reference mass, g/cm3
def fit(rho,C,r,beta=True,groups=GR,full=False):
    g=np.array([groups.index(a) for a in r.grp]); L=np.log(r.D.values/100); s3=3*r.s.values; ng=len(groups); I=np.arange(len(L))
    def nll(q):
        m=np.exp(q[g]+(q[ng+1] if beta else 0)*L); S=C.copy(); S[I,I]+=m*m*(s3**2+np.exp(2*q[ng])); c=np.linalg.cholesky(S); y=np.linalg.solve(c,rho-m); return .5*y@y+np.log(np.diag(c)).sum()
    f=minimize(nll,np.r_[np.full(ng,np.log(1.8)),np.log(.2),np.zeros(int(beta))],method='BFGS',options=dict(gtol=1e-3)); return f
def slope(rho,C,r,groups=GR,s=.2,it=4):
    """fast iterated generalised least squares for beta at fixed scatter (used for the many null runs)"""
    g=np.array([groups.index(a) for a in r.grp]); L=np.log(r.D.values/100); A=np.zeros((len(L),len(groups)+1)); q=np.r_[np.full(len(groups),np.log(1.8)),.1]
    for _ in range(it):
        m=np.exp(q[g]+q[-1]*L); A[:]=0; A[np.arange(len(L)),g]=m; A[:,-1]=m*L; S=C+np.diag(m*m*(9*r.s.values**2+s*s)); W=np.linalg.solve(S,A); N=A.T@W; q=q+np.linalg.solve(N,W.T@(rho-m))
    return q,np.sqrt(np.diag(np.linalg.inv(N)))
BINS=[40,50,60,80,100,150,300]
def bins(v,C,r,f,lab=''):
    o=[]
    for a,b in zip(BINS[:-1],BINS[1:]):
        k=np.flatnonzero((r.D>=a)&(r.D<b)); S=C[np.ix_(k,k)]+np.diag(np.full(len(k),.0)); w=np.linalg.solve(S,np.ones(len(k))); o.append((f'{a}-{b}',len(k),round(w@v[k]/w.sum(),3),round(1/np.sqrt(w.sum()),3)))
    print(lab,o)
if __name__=='__main__':
    c=sys.argv[1]
    if c=='twins':
        r,x,C,f,z,i=data('m'); e=np.sqrt(np.diag(C)); print('twins',len(r),'value/error rms',(x*f/e).std().round(3),'mean',(x*f/e).mean().round(3)); bins(x*f,C,r,f,'mean density of nothing (g/cm3) by size')
        for g in GR: k=(r.grp==g).values; w=1/e[k]**2; print(g,k.sum(),'%.3f +- %.3f'%((w*(x*f)[k]).sum()/w.sum(),1/np.sqrt(w.sum())))
    if c in('flips','inject'):
        r,x,C,f,z,i=data('g')
        if c=='inject': d=(z['x1']-z['x'])[i]; xi=z['xi'][i]; bins((d-xi)*f,C,r,f,'recovered minus injected, density'); [print(f'{a}-{b}','recovered share %.3f +- %.3f'%(((w:=1/np.diag(C)[k]*f[k]**2)*d[k]*xi[k]).sum()/(w*xi[k]**2).sum(),1/np.sqrt((w*xi[k]**2).sum()))) for a,b in zip(BINS[:-1],BINS[1:]) for k in [((r.D>=a)&(r.D<b)).values]]
        else:
            rng=np.random.default_rng(5); L=np.log(r.D.values/100); g=np.array([GR.index(a) for a in r.grp]); al=np.log([1.6,1.6,2.8,3.3])
            for be in (0.,.27):
                Q=[]; E=[]
                for j in range(200): m=np.exp(al[g]+be*L); t=m*np.exp(rng.normal(0,.2,len(m)))*np.exp(3*r.s.values*rng.normal(size=len(m)))/np.exp(4.5*r.s.values**2); q,e=slope(t+z['null'][i,j]*f,C,r); Q.append(q[-1]); E.append(e[-1])
                print('true beta',be,'found %.3f, scatter %.3f, formal error %.3f'%(np.mean(Q),np.std(Q),np.mean(E)))
