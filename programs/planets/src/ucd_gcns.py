"""Ultracool candidates from the Gaia nearby star catalogue (GCNS, EDR3) + UltracoolSheet matches -> out/ucd_cat.parquet"""
import pandas as pd, numpy as np
O='programs/planets/out/'; L=[l for l in open('data/planets/ucd/gcns.tsv') if not l.startswith('#') and l.strip()]; h=L[0].rstrip('\n').split('\t'); g=pd.DataFrame([l.rstrip('\n').split('\t') for l in L[3:]],columns=h); g['source_id']=g.GaiaEDR3.str.strip().astype('int64')
for c in h[1:]: g[c]=pd.to_numeric(g[c].str.strip(),errors='coerce')
g['MG']=g.Gmag+5*np.log10(g.Plx)-10; g['grp']=g.Gmag-g.RPmag; g['MK']=g.Ksmag+5*np.log10(g.Plx)-10; print('GCNS plx>24, G>12.5:',len(g),'prob>.38',(g.GCNSprob>.38).sum())
s=pd.read_csv('data/planets/ucd/sheet/Main.csv',low_memory=False); ra,de=s.ra_j2000_formula.astype(float),s.dec_j2000_formula.astype(float); r2=g.RA_ICRS-16*g.pmRA/3.6e6/np.cos(np.radians(g.DE_ICRS)); d2=g.DE_ICRS-16*g.pmDE/3.6e6
from scipy.spatial import cKDTree
xyz=lambda a,d: np.column_stack([np.cos(np.radians(d))*np.cos(np.radians(a)),np.cos(np.radians(d))*np.sin(np.radians(a)),np.sin(np.radians(d))]); D,i=cKDTree(xyz(ra,de)).query(xyz(r2,d2)); D=np.degrees(D)*3600; k=D<4; sc=[c for c in s.columns if 'spt' in c.lower()][:14]; print(sc); g['sheet']=np.where(k,s.name.values[i],''); g['sheet_i']=np.where(k,i,-1)
for c in ('sptnum_formula','sptnum','spt_opt','spt_ir','multiplesystem_unresolved_in_this_table','youth_evidence','plx_formula'):
    if c in s: g[c]=np.where(k,s[c].values[i],None)
g.to_parquet(O+'gcns24.parquet'); print('matched sheet',k.sum()); print(g[k][['MG','grp','MK']].describe().round(2))
