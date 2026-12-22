import sys,os; sys.path[:0]=['programs/lensing']; import cuts_a as q, numpy as np, pandas as pd
d,n=q.load(); S='data/lensing/tier_a'
i=pd.concat([pd.read_parquet(S+f'/{x}.parquet') for x in ('i1','i2')],ignore_index=True); fi=q.feats(i,'p'); fm=q.feats(d,'m'); fp=q.feats(d,'p')
for f,s,x in ((fi,'p',i),(fm,'m',d),(fp,'p',d)): f['rms']=x[s+'_rms']; f['mu']=f.tE*0+x[s+'_thE']/x[s+'_tE']; f['sn']=f.rms/x[s+'_noise']
L={**q.C,'dast':-40,'rphot':4,'rast':3,'ksig':4,'nev':3}; w=i.ithE>1; print(n,"files")
def rep(nm,g): 
    a=g(fi)[w]; u=abs(i.iu0[w]); print(nm.ljust(34),"eff",[round(a[(u>=k)&(u<k+1)].mean(),2) for k in range(5)],"mirror",g(fm).sum(),"real",g(fp).sum())
P=lambda f:(f.M<150)&(f.M>.05)&(f.mu<80)&(f.mu>.5)
rep("base",lambda f:q.passed(f)); rep("base+phys",lambda f:q.passed(f)&P(f)); rep("loose",lambda f:q.passed(f,L)); rep("loose+phys",lambda f:q.passed(f,L)&P(f))
for r in (.007,.01,.015): rep(f"loose+phys rms>{r}",lambda f:q.passed(f,L)&P(f)&(f.rms>r))
for r in (.007,.01,.015): rep(f"base+phys rms>{r}",lambda f:q.passed(f)&P(f)&(f.rms>r))
for r in (0,5,10,20): rep(f"base+phys dast>{r}",lambda f:q.passed(f)&P(f)&(f.dast>r))
for r in (0,5,10,20): rep(f"loose+phys dast>{r}",lambda f:q.passed(f,L)&P(f)&(f.dast>r))
