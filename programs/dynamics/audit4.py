"""Independent check of the orbit node: archive velocity scatter (gaia_source summary columns, not epochs)."""
import sys; sys.path.insert(0,'.')
import numpy as np, pandas as pd
from gdr4 import tap
o=pd.read_csv('nodes/which-gaia-small-orbits-are-real/data/orbits.csv.gz')
o=o[o.mass_if_dark_mjup.between(13,80)&(o.expected_sn>3)]
L=o[o.period_d.between(1500,2000)&(o.significance<40)]
G={'long Orbital':L[L.solution_type=='Orbital'],'long Poorly':L[L.solution_type=='OrbitalPoorlyConstrained'],'long Alternative strict':L[(L.solution_type=='OrbitalAlternative')&(L.strict==1)],
 'control 400-1000 d sig 10-40':o[o.period_d.between(400,1000)&o.significance.between(10,40)&(o.solution_type=='Orbital')]}
for k,g in G.items():
  ids=g.source_id.sample(min(len(g),900),random_state=1).tolist()
  r=tap.tap("select source_id,radial_velocity,radial_velocity_error,rv_renormalised_gof,rv_nb_transits,rvs_spec_sig_to_noise from gaiadr4.gaia_source where source_id in (%s)"%','.join(map(str,ids)))
  m=r.merge(g,on='source_id');m=m[m.rv_renormalised_gof.notna()];m["rv_chisq_pvalue"]=np.where(m.rv_renormalised_gof>4,0,1)
  print(k,len(g),'with p',len(m),'median expected S/N',round(m.expected_sn.median(),1),'p<0.01:',round((m.rv_chisq_pvalue<.01).mean(),3),'sn>6:',round((m[m.expected_sn>6].rv_chisq_pvalue<.01).mean(),3),(m.expected_sn>6).sum(), 'by lambda<.4:',round((m[m['lambda']<.4].rv_chisq_pvalue<.01).mean(),3),'>.7',round((m[m['lambda']>.7].rv_chisq_pvalue<.01).mean(),3))
