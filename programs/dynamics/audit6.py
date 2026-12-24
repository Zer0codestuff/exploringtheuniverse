import numpy as np,pandas as pd
D='nodes/which-gaia-small-orbits-are-real/data/'
o=pd.read_csv(D+'orbits.csv.gz')
a=o[o.mass_if_dark_mjup.between(13,80)&o['lambda'].notna()]
g=a[(a.solution_type=='Orbital')&a.period_d.between(1500,2000)&(a.significance<40)]
b=[-9,0,.2,.4,.6,.8,1,1.2,1.5,2,99]
for s0,s1 in((0,1),(1,2),(2,3),(3,5),(5,8),(8,99)):
  h=g[g.expected_sn.between(s0,s1)];print('S/N',s0,s1,len(h),'>0.6:',round((h['lambda']>.6).mean(),3),np.histogram(h['lambda'],b)[0],'verdict',h.verdict.value_counts().to_dict(),'sig',h.significance.median(),'mass',h.mass_if_dark_mjup.median(),'mean p',round(h.p_moves_as_predicted.mean(),2))
i=pd.read_csv(D+'injections.csv');j=i[i.fitted_period_d.between(1500,2000)&i.fitted_mass_mjup.between(13,80)&(i.significance<40)]
ok=abs(np.log(j.fitted_period_d/j.true_period_d))<.25
print('injections',len(j),'true period near',ok.mean(),'lambda near',j[ok]['lambda'].describe().round(2).to_dict(),'>0.6',(j[ok]['lambda']>.6).mean());print('far >0.6',(j[~ok]['lambda']>.6).mean(),j[~ok]['lambda'].median())
