"""DR4 source rows and NSS solutions for the ultracool sample -> out/ucd_dr4.parquet, out/ucd_nss.parquet"""
import sys; sys.path.insert(0,'.'); from gdr4 import tap; import pandas as pd
from multiprocessing.pool import ThreadPool
O='programs/planets/out/'; ids=pd.read_parquet(O+'ucd_sel.parquet').source_id.tolist(); B=[ids[i:i+200] for i in range(0,len(ids),200)]
c="source_id,ra,dec,parallax,parallax_error,pmra,pmdec,radial_velocity,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,ipd_gof_harmonic_phase,ipd_frac_odd_win,astrometric_excess_noise,astrometric_matched_transits,visibility_periods_used,nu_eff_used_in_astrometry,pseudocolour"
q=lambda s: tap.tap(s,timeout=170,retries=6)
R=ThreadPool(3).map(lambda b: q(f"select {c} from gaiadr4.gaia_source where source_id in ({','.join(map(str,b))})"),B,chunksize=1); d=pd.concat(R,ignore_index=True); d.to_parquet(O+'ucd_dr4.parquet'); print('dr4 rows',len(d),'of',len(ids),flush=True)
N=[]
for t in ('nss_two_body_orbit','nss_multiple_orbits','nss_acceleration_astro','nss_two_body_orbit_supp','nss_acceleration_astro_supp','nss_masses'):
    for b in B:
        try: x=q(f"select * from gaiadr4.{t} where source_id in ({','.join(map(str,b))})"); N.append(x.assign(tab=t)) if len(x) else None
        except Exception as e: print(t,str(e)[:80],flush=True)
n=pd.concat(N,ignore_index=True); n=n[[k for k in n if n[k].map(type).nunique()<4]]; 
for k in n.columns:
    if n[k].dtype==object: n[k]=n[k].astype(str)
n.to_parquet(O+'ucd_nss.parquet'); print(n.tab.value_counts())
