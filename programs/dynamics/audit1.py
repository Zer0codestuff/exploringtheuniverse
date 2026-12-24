"""Independent recomputation of headline numbers of five planets nodes from their shipped tables."""
import numpy as np, pandas as pd
from scipy.stats import gamma, binom
N='nodes/'
print('=== orbits')
o=pd.read_csv(N+'which-gaia-small-orbits-are-real/data/orbits.csv.gz')
print(len(o),o.source_id.is_unique, o.solution_type.value_counts().to_dict())
b=o[o.mass_if_dark_mjup.between(13,80)]
print('13-80',len(b)); L=b[b.period_d.between(1500,2000)&(b.significance<40)]
print('long weak all types',len(L),len(L)/len(b)); print(L.solution_type.value_counts().to_dict())
print('long weak Orbital+OPC', L.solution_type.isin(['Orbital','OrbitalPoorlyConstrained']).sum())
print('P 1500-2000 all sig',b.period_d.between(1500,2000).sum())
print('mean p',b.p_moves_as_predicted.mean(),'long',L.groupby('solution_type').p_moves_as_predicted.mean().to_dict())
t=b[b['lambda'].notna()&b.lambda_error.notna()]
print('tested with lambda',len(t))
def med(x): 
    x=x[x.expected_sn>0]; w=1/(x.lambda_error**2+.3**2); return len(x),round(np.average(x['lambda'],weights=w),3),round(np.median(x['lambda']),3)
for ty,g in L[L['lambda'].notna()].groupby('solution_type'): print('  long',ty,med(g), 'sn>3',med(g[g.expected_sn>3]))
g=o[(o.gold==1)]; gb=g[g.mass_if_dark_mjup.between(13,80)]
print('gold',len(g),len(gb),'15-35',g.mass_if_dark_mjup.between(15,35).sum(),'weak1yr total',(g.one_year_weak==1).sum(),'13-80',(gb.one_year_weak==1).sum(),'15-35',((g.one_year_weak==1)&g.mass_if_dark_mjup.between(15,35)).sum())
w=gb[gb.one_year_weak==1]
for k,x in w.groupby('has_standard_and_alternative_orbit'): print('  1yr both=',k,len(x),x['lambda'].notna().sum(),'med lambda',x['lambda'].median(), 'w',np.average(x['lambda'].dropna(),weights=1/x.lambda_error.dropna()**2) if x['lambda'].notna().any() else None)
print('gold other',med(gb[(gb.one_year_weak!=1)&gb['lambda'].notna()]))
x=g[(g.one_year_weak==1)&g.mass_if_dark_mjup.between(15,35)];print(x[['source_id','period_d','significance','has_standard_and_alternative_orbit','lambda','lambda_error','p_moves_as_predicted']].to_string())
print('=== giants')
s=pd.read_csv(N+'giants-around-smallest-stars/data/sample.csv');d=pd.read_csv(N+'giants-around-smallest-stars/data/detections.csv');i=pd.read_csv(N+'giants-around-smallest-stars/data/injections.csv')
print(len(s),len(i),i.source_id.nunique(),s.clean.sum(), s.source_id.is_unique)
def rate(det,inj,ns,lo,hi,sm,pc,mc):
    pass
for (a,b_) in [(.075,.2),(.2,.66)]:
    c=s[s.clean&s.star_mass.between(a,b_)]
    for lo,hi in [(.3,3),(1,13)]:
        ii=i[i.star_mass.between(a,b_)]; ii=ii[ii.source_id.isin(c.source_id)]
        box=lambda P,M:(P>100)&(P<1400)&(M>lo)&(M<hi)
        inn=box(ii.true_period,ii.true_mass); w=ii.true_mass**0.0
        rec=box(ii.period,ii.planet_mass)&(ii.S>22)&(ii.S_acc>15)
        for q in (0,-.3):
            w=ii.true_mass**q; cp=w[rec].sum()/w[inn].sum()
            dd=d[d.clean&d.star_mass.between(a,b_)&box(d.period_fit,d.mass_fit)]
            n=len(dd); g_=gamma(n+.5,scale=1/(len(c)*cp)); print(a,lo,hi,'N',len(c),'n',n,'compl',round(cp,3),'rate% raw',round(100*n/len(c)/cp,2),'med',round(100*g_.median(),2),np.round(100*g_.ppf([.16,.84]),2))
print(d[['name','star_mass','period_fit','mass_fit','S','clean','literature']].to_string())
print('=== WD'); s=pd.read_csv(N+'no-planets-around-white-dwarfs/data/sample.csv'); i=pd.read_csv(N+'no-planets-around-white-dwarfs/data/injections.csv')
print(len(s),s.injected.sum(),i.source_id.nunique(),len(i))
for lo,hi in [(1,3),(3,13),(1,13)]:
    x=i[i.separation_au.between(1,5)&i.planet_mass.between(lo,hi)]
    for T in (22,): r=((x.S>T)&(x.S_acc>15)).mean(); print(lo,hi,len(x),'T',T,round(r,3),'limit',round(300/(888*r),2))
q=s[(s.S>22)&(s.S_acc>15)]; print(len(q),q.planet_mass.describe()); print(q[q.planet_mass<20])
