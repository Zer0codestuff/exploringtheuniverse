"""Audit of faint-nitrogen-stars-low-mass: DR3 against DR4 parallax and wide companions (DR3 on the VizieR mirror) for the 17 and the 27 stars"""
import io,requests,numpy as np,pandas as pd
N='nodes/faint-nitrogen-stars-low-mass/';C=pd.read_csv(N+'candidates.csv');K=pd.read_parquet(N+'raw/cand.parquet');n=C[(C.cnz>4)&(C.cls!='not grey')];m=pd.read_parquet(N+'raw/members.parquet');m=m[m.kind=='member']
def viz(**k):
    for a in range(4):
        try:
            x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'I/355/gaiadr3','-out':'Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,e_pmRA,pmDE,e_pmDE,RUWE,Gmag,BP-RP,NSS','-out.max':'20000',**k},timeout=120).text;break
        except requests.RequestException:continue
    L=[l for l in x.splitlines() if l and not l.startswith('#')]
    return pd.read_csv(io.StringIO('\n'.join([L[0]]+L[3:])),sep='\t',skipinitialspace=True) if len(L)>3 else pd.DataFrame()
from concurrent.futures import ThreadPoolExecutor
ids=[(i,'17') for i in n.source_id]+[(i,'27') for i in m.gaia_dr3 if i not in set(n.source_id)]
def one(a):
    i,g=a;s=viz(Source=str(i))
    if not len(s):return a,None,None
    s=s.iloc[0];r=min(3e4*s.Plx/1000,900);w=viz(**{'-c':f'{s.RA_ICRS:.6f} {s.DE_ICRS:+.6f}','-c.rs':f'{r:.0f}','Plx':f'{s.Plx*.85:.3f}..{s.Plx*1.15:.3f}'})
    return a,s,w
with ThreadPoolExecutor(4) as E:R=list(E.map(one,ids))
d=[]
for (i,g),s,w in R:
    if s is None:print(i,g,'not in DR3');continue
    k=K[K.source_id==i];z=(k.parallax.iloc[0]-s.Plx)/s.e_Plx if len(k) else np.nan;d.append((g,s.Plx,s.e_Plx,z,s.RUWE,s.NSS))
    if len(w):
        w=w[w.Source!=i].copy()
        if len(w):
            w['th']=np.hypot((w.RA_ICRS-s.RA_ICRS)*np.cos(np.radians(s.DE_ICRS)),w.DE_ICRS-s.DE_ICRS)*3600;w['sep']=w.th/s.Plx*1000;w['dv']=np.hypot(w.pmRA-s.pmRA,w.pmDE-s.pmDE)*4.7405/s.Plx;w['ev']=np.hypot(w.e_pmRA,w.e_pmDE)*4.7405/s.Plx;w['zp']=(w.Plx-s.Plx)/np.hypot(w.e_Plx,s.e_Plx);q=w[(abs(w.zp)<3.5)&(w.dv<1.5*np.sqrt(1774*1.2/w.sep)+3*w.ev)]
            for c in q.itertuples():print(f'COMPANION of {i} ({g}): {c.Source} G {c.Gmag:.2f} BP-RP {c._12} sep {c.th:.1f} arcsec {c.sep:.0f} AU, dv {c.dv:.2f} +- {c.ev:.2f} km/s, dplx {c.zp:.1f} sigma, plx {s.Plx:.2f}, M_G {c.Gmag+5*np.log10(s.Plx/100):.2f}')
d=pd.DataFrame(d,columns='g plx e z ruwe nss'.split());print(d.groupby('g').agg(n=('plx','size'),zmed=('z','median'),zmax=('z',lambda x:x.abs().max()),ruwe=('ruwe','median'),ruwemax=('ruwe','max'),nss=('nss','sum')).round(2))
