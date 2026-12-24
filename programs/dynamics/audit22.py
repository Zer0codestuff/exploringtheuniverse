"""Audit of laser-lines-250-million-stars: the unexplained star in catalogues, and single visits of its neighbours at the same instrument wavelength"""
import sys,io,zipfile,requests,numpy as np,pandas as pd
N='nodes/laser-lines-250-million-stars/';sys.path.insert(0,N+'lib');import visits as V,spec as L
I=5266564936456656128
def viz(src,out,**k):
    try:x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':src,'-out':out,'-out.max':'60',**k},timeout=90).text
    except Exception as e:return 'ERR '+repr(e)[:80]
    return '\n'.join([l for l in x.splitlines() if l and not l.startswith('#')][:12])
s=viz('I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,Gmag,BP-RP,Plx,RUWE,RV,e_RV,VarFlag,NSS,GRVSmag,Vbroad,Teff,logg,[Fe/H]',Source=str(I));print(s);r=s.splitlines()[-1].split('\t');c=f'{r[1].strip()} {r[2].strip()}'
for nm,t in(('GALAH DR3','J/MNRAS/506/150/stars'),('VSX','B/vsx/vsx'),('ASAS-SN','II/366/catalog'),('2MASS','II/246/out'),('AllWISE','II/328/allwise'),('SkyMapper','II/379/smssdr4'),('TIC','IV/39/tic82'),('Gaia var','I/358/vclassre'),('RAVE','III/283/ravedr6'),('eRASS','J/A+A/682/A34/erass1-m'),('ATNF/any','I/259/tyc2')):print('==',nm);print(viz(t,'*' if nm in('VSX','ATNF/any') else '**' if nm=='GALAH DR3' else '',**{'-c':c,'-c.rs':'5'})[:900])
