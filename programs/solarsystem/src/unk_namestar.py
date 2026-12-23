"""Wrong names whose speed inside the transit does not fit, or without an owner: is there a still star at the place? Gaia DR4 stars at the date of observation. -> name_stars.csv"""
import sys; sys.path[:0]=['.']
import numpy as np,pandas as pd; from gdr4.tap import tap; D='data/solarsystem/unk/'; N='nodes/gaia-dr4-wrong-asteroid-names/'
d=pd.read_csv(N+'wrong_names.csv',dtype={'right_body_dr4_source':str}); k=d[(d.kind=='unknown')|((d.kind=='asteroid')&(d.speed_fits_right.astype(str)!='True')&(d.brightness_fits_right.astype(str)!='True'))]
o=pd.read_parquet(D+'unnum.parquet',columns=['source_id','transit_id','epoch','ra','dec','g_mag','position_angle_scan']); v=pd.read_parquet(D+'vel_unnum.parquet').set_index('transit_id'); R=[]
for x in k.itertuples():
    g=o[o.source_id==x.source_id].groupby('transit_id').agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean'),G=('g_mag','mean'),n=('ra','size')).sort_values('t')
    for tid,p in g.iterrows():
        s=tap(f"select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag as g from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({p.ra:.7f},{p.dec:.7f},0.0020))"); y=(p.t-2738.5)/365.25; q=dict(source_id=x.source_id,name=x.name_in_dr4,kind=x.kind,right=x.right_body,transit=tid,n=p.n,G=p.G,speed=v.val.get(tid,np.nan),rms=v.rms.get(tid,np.nan) if 'rms' in v else np.nan,place_named=x.place_named,place_right=x.place_right)
        if len(s): z=np.hypot((s.ra+s.pmra.fillna(0)/3.6e6*y/np.cos(np.radians(p.dec))-p.ra)*np.cos(np.radians(p.dec)),s.dec+s.pmdec.fillna(0)/3.6e6*y-p.dec)*3600; j=z.idxmin(); q.update(star_id=str(s.source_id[j]),star_sep=z[j],star_G=s.g[j])
        R.append(q)
r=pd.DataFrame(R); r.to_csv(D+'name_stars.csv',index=False); print(r.drop(columns=['transit','source_id']).round(2).to_string())
