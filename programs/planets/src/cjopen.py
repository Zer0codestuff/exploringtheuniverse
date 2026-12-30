"""THE COUNT. Rules frozen in LOG.md 29 Dec before this file was first run."""
import sys; sys.path.insert(0,'programs/planets/src'); from cjcomp import *; from scipy.stats import gamma, poisson
a=pd.read_parquet('programs/planets/out/fgk_b.parquet'); a=a[a.S.notna()&(a.rms1<2.2*a.se)&(a.n>=22)].drop_duplicates('sid')
d=a[(a.S>22)&(a.S_acc>15)&(a.lfv<-3)&a.P.between(365.25,3000)&a.m.between(1,20)].copy(); R=pd.read_parquet(D+'real.parquet'); R=R[R.pl_orbper.between(365.25,3000)&R.pl_bmassj.between(1,20)]; d['known']=d.sid.map(R.drop_duplicates('sid').set_index('sid').pl_name)
if __name__=='__main__':
    print('HOSTS IN THE BOX',len(d),'| 365 to 1500 d',(d.P<1500).sum(),'| 1500 to 3000 d',(d.P>=1500).sum(),'| S > 30:',(d.S>30).sum()); print('known velocity giants in the box found in the box',d.known.notna().sum(),'of',R.sid.nunique(),'(expected 25.6 +- 2.3); below 1500 d',d[d.P<1500].known.notna().sum())
    for nm,b,leak in (('365 to 1500 d',(365.25,1500,1,20),0.),('1500 to 3000 d',(1500,3000,1,20),4.),('box',BOX,4.)):
        k=int((d.P.between(*b[:2])).sum()); c=comp(b); fa=c[0]+c[1]; N=NQ+len(d); q=gamma.ppf([.025,.16,.5,.84,.975],k+.5); r=(q-leak)/(N*fa)*100; print(f'{nm:16s} k {k} factor {fa:.2f} leaks {leak}: {r[2]:.2f}% [{r[1]:.2f}, {r[3]:.2f}], 95% {r[0]:.2f} to {r[4]:.2f}')
    print(d[['sid','name','G','plx','M','P','e','m','S','S_acc','S_sa','lfv','ruwe','known']].sort_values('P').round(2).to_string(index=False)); d.drop(columns=['Z0']).to_parquet(D+'open.parquet')
    q=R[~R.sid.isin(d.sid)].drop_duplicates('sid').merge(a[['sid','S','S_acc','lfv','P','m']],on='sid',how='left',suffixes=('','_b')); print('MISSED known giants'); print(q[['pl_name','pl_orbper','pl_bmassj','S','S_acc','lfv','P','m']].round(2).to_string(index=False))
