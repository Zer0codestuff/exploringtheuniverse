"""fill parallax (NSS solutions, DR3 fallback) and 2MASS for the DPAC hosts that lack them in out/dpac93p.parquet"""
import pandas as pd, numpy as np, io, requests, time
O='programs/planets/out/'; p=pd.read_parquet(O+'dpac93p.parquet').set_index('source_id'); N=pd.concat([pd.read_parquet(O+f'nss_{t}.parquet') for t in ('two_body_orbit','two_body_orbit_supp','multiple_orbits','multiple_orbits_supp')]); N=N.dropna(subset=['parallax']).drop_duplicates('source_id').set_index('source_id')
b=p.parallax.isna(); print('no parallax',b.sum(),'in NSS',p.index[b].isin(N.index).sum(),p.columns.tolist())
for c in ('parallax','parallax_error','pmra','pmdec'): p[c]=p[c].fillna(N[c].reindex(p.index).astype(float))
for s in p.index[p.j_m.isna()]:
    r=p.loc[s]; a=r.ra-17.5*np.nan_to_num(r.pmra)/3.6e6/np.cos(np.radians(r.dec)); d=r.dec-17.5*np.nan_to_num(r.pmdec)/3.6e6
    for k in range(4):
        try:
            t=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'II/246/out','-c':f'{a:.6f} {d:+.6f}','-c.rs':'3','-out':'_r,Jmag,Hmag,Kmag,Qflg'},timeout=60).text; L=[l.split('\t') for l in t.splitlines() if l and not l.startswith('#')]
            if len(L)>3: v=sorted(L[3:],key=lambda x: float(x[0]))[0]; p.loc[s,['sep_t','j_m','h_m','k_m']]=[float(x) if x.strip() else np.nan for x in v[:4]]; p.loc[s,'n_t']=len(L)-3; print(s,v)
            else: print(s,'none')
            break
        except Exception as e: time.sleep(4)
p.reset_index().to_parquet(O+'dpac93p.parquet'); print(p.parallax.isna().sum(),p.j_m.isna().sum())
