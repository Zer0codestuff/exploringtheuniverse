"""Metal content of the FGK sample and of the California Legacy Survey stars on one scale (Gaia GSP-Spec calibrated), with the HD to Gaia match from SIMBAD."""
import sys,re,os,io; sys.path.insert(0,'.')
import pandas as pd, requests
from gdr4 import tap
D='data/planets/cj/'; md=sys.argv[1]
def sv(d,f): d.to_parquet(D+f+'.tmp'); os.rename(D+f+'.tmp',D+f); print(f,len(d),d.notna().mean().round(2).to_dict(),flush=True)
if md=='ids':
    s=pd.read_csv(D+'cls/stellar_parameters.csv',dtype={'name':str}); o=[]
    def nm(x):
        x=x.strip(); m=re.match(r'^(\d+)([ab]?)$',x)
        if m: return ('HD '+m[1]+(' '+m[2].upper() if m[2] else ''))
        m=re.match(r'^(hip|gl|gj)\s*(\d+)([ab]?)$',x.lower())
        return ({'hip':'HIP','gl':'GJ','gj':'GJ'}[m[1]]+' '+m[2]+(' '+m[3].upper() if m[3] else '')) if m else x
    s['sim']=s.name.map(nm)
    for i in range(0,len(s),240):
        q="select i.id as sim, j.id as gid from ident as i join ident as j on i.oidref=j.oidref where j.id like 'Gaia DR3%' and i.id in ("+','.join("'%s'"%x for x in s.sim[i:i+240])+")"
        r=requests.post('https://simbad.cds.unistra.fr/simbad/sim-tap/sync',data=dict(request='doQuery',lang='adql',format='csv',query=q),timeout=50); o.append(pd.read_csv(io.StringIO(r.text)))
    o=pd.concat(o); o['sim']=o.sim.str.replace(r'\s+',' ',regex=True); o['source_id']=o.gid.str.split().str[-1].astype('int64'); s['sim']=s.sim.str.replace(r'\s+',' ',regex=True)
    sv(s.merge(o.drop_duplicates('sim'),on='sim',how='left')[['name','sim','source_id','fe_c','mass_c','logg_c','parallax','mv','bvcolor','teff_c']],'cls_ids.parquet')
else:
    I=pd.read_parquet('programs/planets/out/fgk_b.parquet').sid.tolist() if md=='fgk' else pd.read_parquet(D+'cls_ids.parquet').source_id.dropna().astype('int64').tolist()
    R=pd.concat([tap.tap('select source_id,mh_gspspec_calib,mh_gspspec,teff_gspspec,logg_gspspec from gaiadr4.ap_rvs where source_id in ('+','.join(map(str,I[i:i+800]))+')') for i in range(0,len(I),800)]); sv(R,f'mh_{md}.parquet')
