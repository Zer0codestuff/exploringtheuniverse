"""Same likelihood as the orbit node (signed amplitude unknown), but the wrong orbits may move a little (pieces of longer orbits) instead of exactly zero."""
import numpy as np,pandas as pd,sys
SC=len(sys.argv)>1
D='nodes/which-gaia-small-orbits-are-real/data/'
o=pd.read_csv(D+'orbits.csv.gz');a=o[o['lambda'].notna()&o.mass_if_dark_mjup.between(13,80)&(o.seen_before_freeze==0)]
i=pd.read_csv(D+'injections.csv');i['l']=i['lambda'].abs().clip(upper=3);B=[0,5,10,20,40,1e9];F=np.linspace(0,1,401)
def inj(p0,p1,near):
  j=i[i.fitted_period_d.between(p0,p1)&i.fitted_mass_mjup.between(5,150)];d=abs(np.log(j.fitted_period_d/j.true_period_d));return j[d<.2] if near else j[d>=.2]
def ev(l,L,e): 
  x=np.asarray(l)[None]*L[:,None]/e[:,None]**2;return np.exp(np.logaddexp(x,-x)-np.log(2)-.5*np.asarray(l)[None]**2/e[:,None]**2).mean(1)
def share(g,pr,wrong,near=True):
  ll=np.zeros(len(F));R=inj(*pr,near);W=inj(*pr,False)
  for k in range(5):
    v=g[(g.significance>=B[k])&(g.significance<B[k+1])]
    if not len(v):continue
    e=(v.lambda_error*(v.error_scale if SC else 1)).values;L=v['lambda'].values;r=R[R.significance.between(B[k],B[k+1])].l.values;r=r if len(r)>=5 else R.l.values
    w=[0.] if wrong=='zero' else (W.l.values if wrong=='pieces' else abs(np.random.default_rng(1).normal(0,wrong,300)))
    ll+=np.log(F[:,None]*ev(r,L,e)+(1-F[:,None])*ev(w,L,e)).sum(1)
  q=np.exp(ll-ll.max());c=np.cumsum(q)/q.sum();return [round(F[min(np.searchsorted(c,z),400)],2) for z in(.5,.025,.975)],round(ll.max(),1)
for n,t in(('Orbital','Orbital'),('Poorly','OrbitalPoorlyConstrained')):
 g=a[(a.solution_type==t)&a.period_d.between(1500,2000)&(a.significance<40)]
 for s0,s1 in((.5,10),(.5,3),(3,10)):
  h=g[g.expected_sn.between(s0,s1)];print(n,'S/N',s0,s1,len(h),{str(w):share(h,(1500,2000),w) for w in('zero',.1,.2,.3,'pieces')})
g=a[(a.gold==1)&(a.one_year_weak==0)&a.expected_sn.between(.5,10)];print('gold other',len(g),share(g,(250,3500),'zero'),share(g,(250,3500),.2))
print('injected pieces lambda',inj(1500,2000,False).l.describe().round(2).to_dict())
