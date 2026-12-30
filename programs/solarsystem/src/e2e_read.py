"""reads hc/e2e_*.csv: real share of planted comets found by the whole chain against the share assumed by limits2.py; corrected limits"""
import numpy as np,pandas as pd,glob; from scipy.stats import norm
d=pd.concat([pd.read_csv(f) for f in glob.glob('data/solarsystem/hc/e3e_?.csv')]); d['P']=norm.cdf(d.z0-6.5); d['hit']=(d.z*np.sign(d.A)>6.5); d['good']=d.good.fillna(False).astype(bool); d['found']=d.hit&d.good; d['cut']=d.hit&~d.good; d['hit2']=d.good2.fillna(False).astype(bool)&(d.z2*np.sign(d.A)>6.5)&~d.good; d['any']=d.found|d.hit2; d['nocon']=d.path=='no convergence'; print(len(d),d.path.str[:24].value_counts().to_dict())
n=d[d.lab=='none']; print('nothing planted: |z|>6.5',(n.z.abs()>6.5).sum(),'of',len(n),'pass cuts %.3f'%n.good.mean(),'no convergence',n.nocon.sum(),'path',n.path.value_counts().to_dict())
def tab(q,l): print('%-34s n %4d assumed %.3f | census threshold %.3f | above 6.5 but failing the cuts %.3f | thrown out before the census %.3f | stage two finds %.3f | ALL found %.3f, of assumed %.3f'%(l,len(q),q.P.mean(),q.found.mean(),q.cut.mean(),q.nocon.mean(),q.hit2.mean(),q['any'].mean(),q['any'].sum()/q.P.sum()))
for lab in sorted(set(d.lab)-{'none'}):
    q=d[d.lab==lab]; tab(q,lab+' all'); tab(q[q.a>2.82],lab+' outer')
q=d[d.lab!='none']; print('by strength'); [tab(q[(q.z0>=a)&(q.z0<b)],f'true z {a}-{b}') for a,b in ((4,6.5),(6.5,8),(8,12),(12,20),(20,40),(40,80),(80,160),(160,400),(400,1e4),(1e4,1e9)) if ((q.z0>=a)&(q.z0<b)).any()]
L=pd.read_csv('programs/solarsystem/limits_mbc.csv')
for (lab,nm,sc) in (('238P fraction','238P','same active fraction'),('358P fraction','358P','same active fraction'),('238P gas','238P','same gas production'),('358P gas','358P','same gas production')):
    for s,m in (('all main belt',lambda v:v.a>0),('outer belt (a>2.82)',lambda v:v.a>2.82)):
        q=d[(d.lab==lab)&m(d)]; o=L[(L.comet==nm)&(L.scaling==sc)&(L.strength==1)&(L['sample']==s)].iloc[0]; r=(q.found|q.cut).sum()/q.P.sum(); r1=q['any'].sum()/q.P.sum(); rng=np.random.default_rng(1); bs=[(lambda j:q['any'].values[j].sum()/q.P.values[j].sum())(rng.integers(len(q),size=len(q))) for _ in range(500)]; print('%-14s %-20s old Neff %7.0f limit 1 in %6.0f | both stages: ratio %.3f +- %.3f Neff %7.0f limit 1 in %6.0f'%(lab,s,o.Neff,o.Neff/3,r1,np.std(bs),o.Neff*r1,o.Neff*r1/3))

x=d[d.hit2]; print('stage two: recovered/planted median %.4f, 5 to 95 percent %.3f %.3f'%(((x.A2f/x.A).median()),*(x.A2f/x.A).quantile([.05,.95]))); y=d[(d.lab!='none')&(d.z0>20)&~d['any']]; print('strong ones not found',len(y),'of',((d.lab!='none')&(d.z0>20)).sum()); print(y[['num','a','D','lab','z0','path','m0','z','f','drop','nG','z2','f2','drop2','nG2','ngp2','med2']].round(2).head(12).to_string())
