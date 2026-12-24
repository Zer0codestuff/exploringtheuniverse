import sys;sys.path.insert(0,'.')
from gdr4 import tap
import pandas as pd
c="source_id,ra,dec,ra_error,dec_error,phot_g_mean_mag,phot_g_n_obs,astrometric_params_solved,matched_transits,duplicated_source,ipd_frac_multi_peak"
print(tap.tap('select * from gaiadr4.gaia_source where source_id in (2784185886475192192,2784185886475192195)').T.dropna(how='all').to_string()[:9000],flush=True)
for rel in():
    try:print(rel,tap.tap(f"select {c} from {rel}.gaia_source where contains(point(ra,dec),circle(17.810064,17.224607,{2/3600}))=1").T.to_string(),flush=True)
    except Exception as e:print(rel,str(e)[-300:],flush=True)
t=pd.read_csv('nodes/gaia-dr4-quasar-pairs-hubble-check/data/hubble_gaia_table.csv',dtype={'gaia_source_id':'Int64'});h=t[t.hubble_pair&t.gaia_source_id.notna()]
for r in h.itertuples():
    i=int(r.gaia_source_id);S=2**35;lo=i//S*S  # same HEALPix-12 cell
    x=tap.tap(f"select source_id,ra,dec,phot_g_mean_mag from gaiadr4.gaia_source where source_id between {lo} and {lo+S-1}");a=x[x.source_id==i]
    if not len(a):print(r.target,'not found');continue
    a=a.iloc[0];import numpy as np
    x['e']=(x.ra-a.ra)*3.6e6*np.cos(np.radians(a.dec));x['n']=(x.dec-a.dec)*3.6e6;x['d']=np.hypot(x.e,x.n);y=x[(x.d<700)&(x.d>0)]
    print(r.target,'Hubble',round(r.hubble_sep_mas),round(r.hubble_pa_deg),'| DR4 neighbours',[(int(s.source_id),round(s.d),round(float(np.degrees(np.arctan2(s.e,s.n))%360)),round(s.phot_g_mean_mag,2)) for s in y.itertuples()],'main G',round(a.phot_g_mean_mag,2),flush=True)
