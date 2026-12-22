"""box detections of the FGK sample against the NASA archive (sky match 60 arcsec)"""
import pandas as pd, numpy as np
O='programs/planets/out/'; d=pd.read_csv(O+'fgk_det.csv'); g=pd.read_parquet(O+'fgk_sel.parquet').drop_duplicates('source_id').set_index('source_id'); n=pd.read_csv('data/planets/fgk/nasa.csv'); e=pd.read_parquet(O+'nss_two_body_orbit.parquet').drop_duplicates('source_id').set_index('source_id')
d=d[d.ok&(d.m<40)]; R=[]
for _,r in d.iterrows():
    s=g.loc[r.sid]; q=n[np.hypot((n.ra-s.RA_ICRS)*np.cos(np.radians(s.DE_ICRS)),n.dec-s.DE_ICRS)*3600<60]; ps='; '.join(f"{x.pl_name} P{x.pl_orbper:.0f} m{x.pl_bmasse/317.8:.2f}" for x in q.itertuples()); R.append((r.sid,s.RA_ICRS,s.DE_ICRS,r.G,r.P,r.e,r.m,r.S,r.lfv,r.ruwe,e.period.get(r.sid,np.nan) if 'period' in e else np.nan,ps))
R=pd.DataFrame(R,columns='sid ra dec G P e m S lfv ruwe Pnss known'.split()).sort_values('m'); R.to_csv(O+'fgk_match.csv',index=False); print(R.round(2).to_string(index=False))
