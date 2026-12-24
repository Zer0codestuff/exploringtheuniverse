"""Goal J: fake planets through the frozen model: mean, and pull distribution of random sets with as much weight as the real set"""
import numpy as np,pandas as pd
d=pd.read_parquet('data/dynamics/jup/null2.parquet');rng=np.random.default_rng(3);real=dict(jupiter=(.0023,.030),saturn=(.0044,.045))
for p,g in d.groupby('planet'):
    M=np.stack(g.M).reshape(len(g),6,6);V=np.stack(g.v);A=M.sum(0);C=np.linalg.pinv(A);x=C@V.sum(0);R=V-M@x;S=C@(R.T@R)@C;print(p,len(g),'all: main %+.5f +- %.5f, position %+.4f +- %.4f'%(x[0],S[0,0]**.5,x[2],S[2,2]**.5),'between passages / formal',(np.sqrt(np.diag(S)/np.diag(C))).round(2))
    i=rng.permutation(len(g));o=[];w=np.cumsum(M[i,0,0]);need=1/real[p][0]**2*2.2;b=(w//need).astype(int)
    for k in range(b.max()):
        j=i[b==k];c=np.linalg.pinv(M[j].sum(0));o.append((*(c@V[j].sum(0))[[0,2]],*np.sqrt(np.diag(c))[[0,2]]))
    o=np.array(o);print('  sets',len(o),'scatter main %.4f (formal %.4f), position %.4f (%.4f), largest |pull| %.1f'%(o[:,0].std(),o[:,2].mean(),o[:,1].std(),o[:,3].mean(),abs(o[:,0]/o[:,2]).max()))
