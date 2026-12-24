"""Share of right orbits against signal strength, calibrated only with other classes: null = gold weak one-year + loose short orbits, sound = Orbital 400 to 1400 d."""
import numpy as np,pandas as pd
o=pd.read_csv('nodes/which-gaia-small-orbits-are-real/data/orbits.csv.gz')
a=o[o['lambda'].notna()&o.mass_if_dark_mjup.between(13,80)]
lon=a[(a.solution_type=='Orbital')&a.period_d.between(1500,2000)&(a.significance<40)]
nul=a[(a.solution_type=='OrbitalAlternative')&(a.strict==0)&(a.period_d<100)&(a.significance<10)]
snd=a[(a.solution_type=='Orbital')&a.period_d.between(400,1400)&(a.significance.between(5,40))]
opc=a[(a.solution_type=='OrbitalPoorlyConstrained')&a.period_d.between(1500,2000)&(a.significance<40)]
print('n',len(lon),len(nul),len(snd),len(opc))
rng=np.random.default_rng(0)
for lab,cut in(('mass 13-80',(13,80)),('mass 13-45',(13,45)),('mass 45-80',(45,80))):
 for s0,s1 in((0,.7),(.7,1.5),(1.5,3),(3,5),(5,99)):
  f=[];n=[]
  for d in(nul,snd,lon,opc):
    h=d[d.expected_sn.between(s0,s1)];h=h if d is nul else h[h.mass_if_dark_mjup.between(*cut)];n.append(len(h));x=(h['lambda']>.6).values
    f.append([rng.choice(x,len(x)).mean() for _ in range(400)] if len(x)>4 else [np.nan]*400)
  f=np.array(f);
  r=(f[2]-f[0])/(f[1]-f[0]);q=(f[3]-f[0])/(f[1]-f[0]);print(lab,'S/N',s0,s1,n,'frac>0.6',f.mean(1).round(2),'share right Orbital',np.nanpercentile(r,[16,50,84]).round(2),'Poorly',np.nanpercentile(q,[16,50,84]).round(2))
