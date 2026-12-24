"""G1 rule 5: wide companions (3,500 to 10,000 AU, more than 5 arcsec) of B stars, the parents of the heavy remnants, against F, G, K stars at the same distances; chance pairs from 8 fields 0.35 degrees away"""
import numpy as np,pandas as pd,thirdcount as T
u=pd.read_parquet(T.D+'targ2.parquet');keep=u.grp.isin(['hot','fgk']).values
import glob
n=T.pairs(u,'2') if False else None
o=[]
for f in glob.glob(T.D+'near_2/*.parquet'):
    x=pd.read_parquet(f)
    if len(x):x=x[keep[(x.k//10).astype(int).values]];o.append(x) if len(x) else None
import os;os.makedirs(T.D+'near_2h',exist_ok=True);pd.concat(o,ignore_index=True).to_parquet(T.D+'near_2h/a.parquet')
u['m1']=np.where(u.grp=='hot',np.interp(u.MG.astype(float),[-3.2,-1.5,-.3,.5,1.],[9,6,4,2.8,2.3]),1.);u['m2']=0.
n=T.pairs(u,'2h');z=T.good(n,5.);z=z[z.sep.between(3500,1e4)&(z.MG<9)&(z.dm*4.7405/u.plx.values[z.i.values]<3)]
d=1000/u.plx.values.astype(float);use=(d*5<3500)&(20.5-5*np.log10(d/10)>9)
W=np.histogram(d[(u.grp=='hot')&use],np.arange(0,701,50))[0].astype(float);F=np.histogram(d[(u.grp=='fgk')&use],np.arange(0,701,50))[0];bi=np.clip((d//50).astype(int),0,13)
for lo,hi,nm in((-9,9,'M_G < 9'),(5,9,'M_G 5 to 9')):
    for g,mg in(('hot',(-3.2,1)),('hot',(-3.2,-.5)),('hot',(-.5,1)),('fgk',(-9,20))):
        s=(u.grp==g).values&use&u.MG.between(*mg).values;w=np.ones(len(u))
        if g=='fgk':w=np.where(F[bi]>0,W[bi]/np.maximum(F[bi],1),0)
        y=z[s[z.i.values]&z.MG.between(lo,hi)];a=y[y.f==0];c=y[y.f>0];t=w[s].sum();A=w[a.i.values].sum();C=w[c.i.values].sum()/8;e=np.sqrt((w[a.i.values]**2).sum()+(w[c.i.values]**2).sum()/64)
        print(f'{nm:12s} {g} M_G {mg}: stars {s.sum()} found {len(a)} chance {len(c)/8:.1f} share {100*(A-C)/t:.2f} +- {100*e/t:.2f}%')
