import numpy as np,pandas as pd
o=pd.read_csv('nodes/which-gaia-small-orbits-are-real/data/orbits.csv.gz')
a=o[o.mass_if_dark_mjup.between(13,80)&o['lambda'].notna()&(o.seen_before_freeze==0)]
def like(g,ex):  # share right: ratio about ex with scatter .3, wrong: about 0 with half normal .25
    l=g['lambda'].values;e=g.lambda_error.values*g.error_scale.values;f=np.linspace(0,1,201)
    r=np.exp(-.5*(l-ex)**2/(e**2+.3**2))/np.sqrt(e**2+.3**2);w=np.exp(-.5*l**2/(e**2+.2**2))/np.sqrt(e**2+.2**2)
    L=np.log(f[:,None]*r+(1-f[:,None])*w+1e-12).sum(1);L-=L.max();ok=f[L>-1.92];return round(f[L.argmax()],2),round(ok.min(),2),round(ok.max(),2)
for n,g,ex in(('Orbital 1500-2000 <40',a[(a.solution_type=='Orbital')&a.period_d.between(1500,2000)&(a.significance<40)],.87),
 ('Poorly',a[(a.solution_type=='OrbitalPoorlyConstrained')&a.period_d.between(1500,2000)&(a.significance<40)],.87),
 ('Orbital 400-1500 <10',a[(a.solution_type=='Orbital')&a.period_d.between(400,1500)&(a.significance<10)],.88),
 ('Orbital <100 <10',a[(a.solution_type=='Orbital')&(a.period_d<100)&(a.significance<10)],.81),
 ('gold other',a[(a.gold==1)&(a.one_year_weak==0)],.94)):
    h=g[g.expected_sn>3];print(n,len(g),'share',like(g,ex),'| S/N>3:',len(h),like(h,ex) if len(h) else '')
