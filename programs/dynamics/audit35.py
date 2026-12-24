"""Audit of waste-heat-matched-to-missing-light: is the dusty star really too faint? LAMOST calls it K7, 4198 K (node: 4511 K from the Gaia spectrum). Colour and brightness of nearby dwarfs with the same LAMOST temperature."""
import sys;sys.path.insert(0,'.');import requests,io,numpy as np,pandas as pd
from gdr4.tap import tap
from scipy.spatial import cKDTree
o=[]
for dec in('-10..0','0..12','12..24','24..36','36..48','48..60'):
    x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'V/156/dr7slrs','-out':'RAJ2000,DEJ2000,Teff,logg,[Fe/H],snrr,SubClass','DEJ2000':dec,'Teff':'4000..4700','logg':'>4.3','snrr':'>50','-out.max':'50000'},timeout=100).text;L=[l.split('\t') for l in x.splitlines() if l and l[0]!='#'];o.append(pd.DataFrame(L[3:]).iloc[:,:6])
R=pd.concat(o).apply(pd.to_numeric,errors='coerce').dropna().reset_index(drop=True);R.columns=['ra','de','teff','logg','feh','s'];print('LAMOST',len(R))
import glob
g=pd.concat([x[(x.parallax>4)&x.bp_rp.between(1.2,2.2)&x.dec.between(-10,60)] for x in (pd.read_parquet(f) for f in glob.glob('data/dynamics/third/fgk/*.parquet')) if len(x)]).reset_index(drop=True);g=g[(g.ruwe<1.3)&(g.phot_g_mean_mag<15)].reset_index(drop=True);g['tg']=np.nan;print('Gaia, every 12th bulk file',len(g))
uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
h,i=cKDTree(uv(R.ra,R.de)).query(uv(g.ra-5*g.pmra/3.6e6/np.cos(np.radians(g.dec)),g.dec-5*g.pmdec/3.6e6));k=np.degrees(h)*3600<3;m=g[k].reset_index(drop=True).join(R.iloc[i[k]].reset_index(drop=True)[['teff','logg','feh','s']]);m['MG']=m.phot_g_mean_mag+5*np.log10(m.parallax/100);m.to_parquet('data/dynamics/audit35.parquet');print('matched',len(m))
s=dict(bp=1.7526,MG=12.978+5*np.log10(.097103),tg=4511)
for lo,hi in((4100,4170),(4150,4250),(4230,4350),(4350,4450),(4450,4570)):
    q=m[m.teff.between(lo,hi)&m.feh.between(-.45,.15)&(m.b.abs()>20)];rb=1.48*(q.bp_rp-q.bp_rp.median()).abs().median();rm=1.48*(q.MG-q.MG.median()).abs().median();print(f'LAMOST {lo}-{hi} K: {len(q)} dwarfs, BP-RP {q.bp_rp.median():.2f} +- {rb:.2f}, M_G {q.MG.median():.2f} +- {rm:.2f}, GSP-Phot temperature {q.tg.median():.0f} +- {1.48*(q.tg-q.tg.median()).abs().median():.0f} | star: BP-RP {s["bp"]:.2f}, M_G {s["MG"]:.2f}')
1/0;q=m[m.tg.between(4460,4560)&(m.b.abs()>20)];print('Gaia temperature 4460 to 4560:',len(q),'LAMOST median',q.teff.median(),'5 and 1%',q.teff.quantile([.05,.01]).tolist(),'BP-RP',q.bp_rp.median(),'share redder than the star',(q.bp_rp>s['bp']).mean(),'share with LAMOST below 4220',(q.teff<4220).mean())
