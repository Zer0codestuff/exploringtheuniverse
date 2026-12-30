"""Put Gaia GSP-Spec metals of the 40 pc stars on the scale of the California Legacy Survey, with the stars in both samples (matched by parallax, magnitude and colour)."""
import numpy as np, pandas as pd, os
D='data/planets/cj/'; h=pd.read_parquet(D+'mh_fgk.parquet').drop_duplicates('source_id').set_index('source_id'); g=pd.read_parquet('programs/planets/out/fgk_sel.parquet').drop_duplicates('source_id').set_index('source_id')
s=pd.read_csv(D+'cls/stellar_parameters.csv',dtype={'name':str}); s['plx']=s.parallax*1000; s=s[s.plx>24]; bv=s.bvcolor; R=[]
m=pd.DataFrame(dict(sid=g.index,plx=g.Plx.values,G=g.Gmag.values,C=g.C.values))
for r in s.itertuples():
    k=m[(abs(m.plx-r.plx)<.25)&(abs(m.G+5*np.log10(m.plx)-10-(r.mv-.02-.05*r.bvcolor-.22*r.bvcolor**2))<.25)&(abs(m.C-(.08+1.12*r.bvcolor))<.15)]
    if len(k): R.append((r.name if hasattr(r,'name') else r[2],k.sid.iloc[abs(k.plx-r.plx).values.argmin()],len(k),r.fe_c,r.mass_c,r.teff_c))
x=pd.DataFrame(R,columns='name sid nmatch fe Mcls teff'.split()); x=x[x.nmatch==1].drop_duplicates('sid'); x['mh']=x.sid.map(h.mh_gspspec_calib); x['raw']=x.sid.map(h.mh_gspspec); x['tg']=x.sid.map(h.teff_gspspec); x['M']=x.sid.map(g.M); x=x[(abs(x.tg-x.teff)<400)]
print('CLS stars within 40 pc',len(s),'matched',len(x)); x=x.dropna(subset=['mh','fe'])
for c in('mh','raw'): d=x.fe-x[c]; print(c,len(x),'offset fe - gaia median %.3f, scatter %.3f'%(d.median(),1.4826*(d-d.median()).abs().median()),'by teff',d.groupby(pd.cut(x.teff,[0,4600,5000,5400,5800,6600]),observed=True).median().round(3).tolist(), d.groupby(pd.cut(x.teff,[0,4600,5000,5400,5800,6600]),observed=True).size().tolist())
print('mass, ours minus CLS: median %.3f scatter %.3f'%((x.M-x.Mcls).median(),1.4826*((x.M-x.Mcls)-(x.M-x.Mcls).median()).abs().median()))
# robust map fe = a + b*mh + c*(teff-5200)/500
A=np.c_[np.ones(len(x)),x.mh,(x.tg-5200)/500]; k=np.ones(len(x),bool)
for _ in range(8): q=np.linalg.lstsq(A[k],x.fe[k],rcond=None)[0]; r=x.fe-A@q; k=abs(r)<3*1.4826*np.median(abs(r[k]))
print('map',q.round(3),'scatter %.3f'%r[k].std(),'used',k.sum()); h['fe']=q[0]+q[1]*h.mh_gspspec_calib+q[2]*(h.teff_gspspec.clip(3900,6400)-5200)/500
o=h[['fe']].reset_index(); o.to_parquet(D+'mh_gaia.tmp'); os.rename(D+'mh_gaia.tmp',D+'mh_gaia.parquet'); print('our stars, CLS scale: mean %.3f median %.3f scatter %.3f'%(h.fe.mean(),h.fe.median(),h.fe.std()),'share above +0.1: %.2f'%(h.fe>.1).mean())
print('the matched stars themselves: CLS mean %.3f; share of our stars above 0.9 Msun %.2f'%(x.fe.mean(),(g.M>.9).mean()))
