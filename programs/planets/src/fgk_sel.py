"""FGK main sequence stars within 40 pc from GCNS -> out/fgk_sel.parquet, out/fgk_ids.csv (epochs from the golden sample with cdn.py). Also ultracool sample stars with G < 16 not yet downloaded."""
import pandas as pd, numpy as np, os
O='programs/planets/out/'; L=[l for l in open('data/planets/fgk/gcns.tsv') if not l.startswith('#') and l.strip()]; h=L[0].rstrip('\n').split('\t'); g=pd.DataFrame([l.rstrip('\n').split('\t') for l in L[3:]],columns=h); g['source_id']=g.GaiaEDR3.str.strip().astype('int64')
for c in h[1:]: g[c]=pd.to_numeric(g[c].str.strip(),errors='coerce')
g['MG']=g.Gmag+5*np.log10(g.Plx)-10; g['C']=g.BPmag-g.RPmag
# masses on the main sequence from M_G (Pecaut & Mamajek 2013 table, v2022.04)
MGt=[3.8,4.05,4.47,4.79,5.0,5.27,5.55,5.95,6.23,6.55,7.0,7.31,7.70,8.0]; Mt=[1.14,1.10,1.02,.98,.95,.91,.88,.83,.79,.75,.71,.68,.65,.62]; g['M']=np.interp(g.MG,MGt,Mt)
f=g[(g.Plx>25)&g.MG.between(3.8,7.9)&g.C.between(.6,1.8)].copy(); print(len(f), [(p,int((f.Plx>p).sum())) for p in (100,66.7,50,40,33.3,28.6,25)])
f.to_parquet(O+'fgk_sel.parquet'); u=pd.read_csv(O+'ucd_ids.csv').source_id; d=pd.read_parquet(O+'ucd_dr4.parquet').drop_duplicates('source_id').set_index('source_id').phot_g_mean_mag; u=u[u.map(d)<16.0]
f[['source_id']].to_csv(O+'fgk_ids.csv',index=False); print('ucd G<16',len(u))
