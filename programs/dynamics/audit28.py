"""Audit of waste-heat-matched-to-missing-light: every VizieR table with a row at the dusty star; space velocity; neighbours that move with it and lie above the main sequence"""
import requests,re,numpy as np,pandas as pd
import astropy.units as U;from astropy.coordinates import SkyCoord,Galactic
def viz(pos,r=5):
    x=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'','-c':pos,'-c.rs':r,'-out.max':'3','-out':'*','-out.form':'mini'},timeout=300).text;return x
try:
    x=viz('236.96908 -1.49916');print(len(x));names=re.findall(r'#Name: (\S+)\n(?:#.*\n)*?#Title: (.*)',x);print(len(names));[print(a,'|',b[:140]) for a,b in names];open('data/dynamics/audit28.tsv','w').write(x)
except Exception as e:print('VizieR',repr(e)[:200])
def uvw(ra,de,p,a,d,rv):
    c=SkyCoord(ra*U.deg,de*U.deg,distance=1000/p*U.pc,pm_ra_cosdec=a*U.mas/U.yr,pm_dec=d*U.mas/U.yr,radial_velocity=rv*U.km/U.s).galactic;v=c.velocity.d_xyz.to_value(U.km/U.s);return v,c.cartesian.xyz.to_value(U.pc)
for n,a in(('dusty star',(236.96908,-1.49916,9.7103,-31.658,-23.519,-10.47)),('HD 141569 B',(237.48896,-3.9199,8.948,-16.85,-19.33,-5.94)),('HD 141569 A at -7.6',(237.4906,-3.9213,8.95,-16.9,-19.3,-7.6))):
    v,x=uvw(*a);print(n,'UVW',v.round(1),'XYZ',x.round(0))
v0,x0=uvw(236.96908,-1.49916,9.7103,-31.658,-23.519,-10.47)
d=pd.read_parquet('data/dynamics/audit27.parquet').dropna(subset=['bp_rp']).reset_index(drop=True)
# predicted proper motion of a star that shares the space velocity
c=SkyCoord(d.ra.values*U.deg,d.dec.values*U.deg,distance=1000/d.parallax.values*U.pc);g=c.galactic;l,b=g.l.rad,g.b.rad
vl=-v0[0]*np.sin(l)+v0[1]*np.cos(l);vb=-(v0[0]*np.cos(l)+v0[1]*np.sin(l))*np.sin(b)+v0[2]*np.cos(b)
q=SkyCoord(c.ra,c.dec,pm_ra_cosdec=d.pmra.values*U.mas/U.yr,pm_dec=d.pmdec.values*U.mas/U.yr).galactic;k=4.7405/d.parallax.values
d['dv']=np.hypot(q.pm_l_cosb.value*k-vl,q.pm_b.value*k-vb);d['MG']=d.phot_g_mean_mag+5*np.log10(d.parallax/100);d['up']=np.interp(d.bp_rp,[.3,.6,.8,1.,1.5,2.,2.5,3.,3.5],[2.6,4.2,5.3,6.2,7.7,8.9,10.2,11.6,13.])-d.MG
for r in(2,3,5):m=d.dv<r;print('within',r,'km/s',m.sum(),'more than 1 mag above the main sequence',(m&(d.up>1)&(d.bp_rp>1.2)).sum(),'| same for all stars',round(((d.up>1)&(d.bp_rp>1.2)).mean(),3))
print(d[(d.dv<5)&(d.up>.9)&(d.bp_rp>1.2)][['source_id','ra','dec','parallax','dv','bp_rp','MG','up','ruwe','radial_velocity']].round(2).to_string())
