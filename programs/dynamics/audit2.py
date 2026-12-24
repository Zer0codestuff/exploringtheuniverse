import numpy as np, pandas as pd, sys
sys.path.insert(0,'.')
from scipy.stats import binom,chi2
N='nodes/'
o=pd.read_csv(N+'which-gaia-small-orbits-are-real/data/orbits.csv.gz')
m=o.mass_if_dark_mjup; print('at edges 13.0,80.0,15.0,35.0:',[(m==x).sum() for x in (13,80)],[((m==x)&(o.gold==1)).sum() for x in (15,35)])
c=pd.read_csv(N+'which-gaia-small-orbits-are-real/data/classes.csv');print(c.verdict.value_counts().to_dict(),len(c)); print(c[c.verdict!='sound'].to_string())
print('=== giants windows');T=pd.read_csv(N+'giants-around-smallest-stars/data/windows_tracks.csv');d=pd.read_csv(N+'giants-around-smallest-stars/data/detections.csv')
x=T.merge(d[['source_id','name','star_mass','mass_fit','clean']],on='source_id');x['z']=(x.ff-x.refmed);print(x[['name','star_mass','mass_fit','clean','sep','ff','eff','refmed','refsc','equal']].round(3).to_string())
print('=== ultracool');s=pd.read_csv(N+'gaia-brown-dwarf-planets-are-twins/data/stars.csv');g=pd.read_csv(N+'gaia-brown-dwarf-planets-are-twins/data/signals.csv');i=pd.read_csv(N+'gaia-brown-dwarf-planets-are-twins/data/injections.csv')
print(s.groupby('sample').size().to_dict()); u=s[s['sample']=='ultracool'];print(u.too_bright.value_counts(dropna=False).to_dict(),u.colour_tested.value_counts(dropna=False).to_dict(),((~u.too_bright.astype(bool))&u.colour_tested.astype(bool)).sum())
k=u[(~u.too_bright.astype(bool))];ii=i[(i['sample']=='ultracool')]
for nm,kk in (('not bright',k),('not bright & tested',k[k.colour_tested.astype(bool)])):
  for lo,hi in((1,13),(3,13)):
    j=ii[ii.source_id.isin(kk.source_id)];q=j.true_mass**-.3
    inn=j.true_period.between(100,1400)&j.true_mass.between(lo,hi);rec=j.period.between(100,1400)&j.companion_mass.between(lo,hi)&(j.S>22)&(j.S_acc>15);cp=q[rec].sum()/q[inn].sum();print(nm,len(kk),lo,round(cp,3),'med1',round(118.3/len(kk)/cp,2),'lim1',round(474/len(kk)/cp,2),'lim0',round(300/len(kk)/cp,2))
gu=g[g['sample']=='ultracool'];print(gu.groupby([pd.cut(gu.companion_mass,[0,1,13.3,40]),'too_bright']).size())
C=pd.read_csv(N+'gaia-brown-dwarf-planets-are-twins/data/gaia_candidates_93.csv');b=C[C.gaia_host_mass<.075];print('cands',len(C),len(b));print(b[['source_id','parallax','G','gaia_host_mass','gaia_min_companion_mass','gaia_max_companion_mass','gaia_planet_probability','mag_above_sequence']].to_string())
P=pd.read_csv(N+'gaia-brown-dwarf-planets-are-twins/data/ultracool_photometry.csv');print('overall bright frac',P.too_bright[P.colour_tested].mean(), 'brown only G>17.5',P[P.colour_tested&(P.G+5*np.log10(P.parallax/100)>17.3)].too_bright.mean()); 
for f in(.12,.2,.3):print(f,binom.sf(10,13,f),binom.sf(5,7,f))
print('=== halo');h=pd.read_csv(N+'halo-stars-substellar-companions/data/stars.csv.gz');print(h.group.value_counts().to_dict());h=h[(h.S>22)&(h.S_acc>15)&(h.log10_fap_visit<-3)]
for a,b_ in((5,25),(25,80)):
  for p0,p1 in((100,1500),(1500,2500)):
    y=h[h.companion_mass.between(a,b_)&h.period.between(p0,p1)];print(a,b_,p0,p1,y.groupby('group').size().to_dict(),'median above seq',y.groupby('group').above_sequence_colour.median().round(2).to_dict())
i=pd.read_csv(N+'halo-stars-substellar-companions/data/injections.csv.gz');print('halo inj true P range',i.true_period.min(),i.true_period.max(),i.true_mass.min(),i.true_mass.max())
r=i[(i.S>22)&(i.S_acc>15)]
print('inj P>2500 falling in P<2500:',((r.true_period>2500)).sum(),((r.true_period>2500)&(r.period<2500)).sum())
