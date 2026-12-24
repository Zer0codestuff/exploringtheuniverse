import sys, pandas as pd, numpy as np
f=pd.concat([pd.read_parquet(x) for x in sys.argv[1:]]).drop_duplicates('source_id',keep='last').set_index('source_id');a=pd.read_parquet('data/planets/hv/rdsel.parquet');f=f.join(a[['period','eccentricity','semi_major_axis','A','M1','M2','grp','wdhost','phot_g_mean_mag']],rsuffix='_4');f=f[~f.wdhost.astype(bool)]
f['ok']=(abs(f.P/f.period-1)<.1)&(abs(f.a/f.semi_major_axis-1)<.1)&(abs(f.e-f.eccentricity)<.1);print(f.groupby(['grp',pd.cut(f.period,[0,60,200,800,3000,1e5])],observed=True).ok.agg(['sum','size']).T.to_string())
h=f[f.grp.isin(['HEAVY','MASSIVE'])].sort_values('M2');print(h[['phot_g_mean_mag','M1','M2','period','P','sP','eccentricity','e','se','semi_major_axis','a','sa','A','sA','nv','nearly','early_chi2','early_rms','early_rms_noorbit','ok']].round(3).to_string())
for g,k in f[f.ok&(f.P>100)].groupby('grp',observed=True): print(g,'early chi2/n',round(k.early_chi2.sum()/k.nearly[k.early_chi2.notna()].sum(),2),'median rms',k.early_rms.median().round(3),'no orbit',k.early_rms_noorbit.median().round(2),len(k))
f.to_parquet('data/planets/hv/rdreal.parquet')
