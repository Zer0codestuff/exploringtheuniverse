"""Reads unk_neolim.py: chance that the DR4 search would have listed the object, with the group efficiency of unk_epsfit.py, and the upper limit on the number of unknown objects when none is found.
Checks: known objects of the same kind in DR4 (groups really recorded against groups predicted)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_epsfit as S; D='data/solarsystem/unk/'; kind=sys.argv[1]; RM=float(sys.argv[2]) if len(sys.argv)>2 else 80.
m=pd.read_parquet(D+f'neolim_{kind}.parquet'); R=pd.read_parquet(D+f'neolim_{kind}_tr.parquet'); print('transits V<20.5',(R.V<20.5).sum(),'rate below',RM,((R.V<20.5)&(R.rate<RM)).sum()); R=R[R.rate<RM]; R['name']=R.j; G=S.groups(R[['name','t','p']]); 
z=np.load(D+'eps_post.npz'); P,e=z['P'],z['e']; w=P.ravel(); rng=np.random.default_rng(5); k=rng.choice(len(w),400,p=w); E2,E3=e[k//len(e)],e[k%len(e)]
own=G.name.values.astype(int); L=np.zeros((len(m),400)); 
for h in range(400): np.add.at(L[:,h],own,np.log1p(-np.minimum(G.p2.values*E2[h]+G.p3.values*E3[h],.999999)))
C=1-np.exp(L); m['seen2']=1-np.exp(np.bincount(own,np.log1p(-np.minimum(G.p2+G.p3,.999999)),minlength=len(m))); print('H range',m.H.min(),m.H.max())
def lim(c):                                       # c: 400 values of the mean chance; 95% upper limit on N for zero found, flat prior on N, efficiency marginalised
    N=np.linspace(0,400,4001); L=np.exp(-N[:,None]*c).mean(1); q=np.cumsum(L)/L.sum(); return np.interp(.95,q,N),np.interp(.68,q,N)
for nm,s in (('all',m.H>0),('H 17 to 17.75',m.H>17),('no window V<19.5',m['c19.5']==0),('1 or 2 windows V<19.5',m['c19.5'].between(1,2)),('0 to 5 windows V<19.5',m['c19.5']<=5),('no window V<20',m['c20.0']==0),('0 to 5 windows V<20',m['c20.0']<=5)):
    c=C[s.values]; 
    if len(c)<5: print(nm,len(c)); continue
    x=c.mean(0); print(f'{nm:24s} n {len(c):5d} ({len(c)/len(m):.3f}) with a group {m.seen2[s].mean():.3f} listed {np.median(x):.3f} ({np.quantile(x,.05):.3f} to {np.quantile(x,.95):.3f}) limit 95% {lim(x)[0]:.1f} 68% {lim(x)[1]:.1f}')
