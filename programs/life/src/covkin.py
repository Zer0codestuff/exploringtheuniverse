"""Search 4: vertical velocity spread of the CN-strong faint stars against ordinary stars of equal colour, metal content and distance."""
import numpy as np, pandas as pd, astropy.units as u
from astropy.coordinates import SkyCoord
a=pd.read_parquet("data/life/cov_all.parquet",columns=["source_id","ra","dec","parallax","pmra","pmdec","radial_velocity","rs","bp_rp","mh","dist"]).dropna(subset=["radial_velocity"]); c=pd.read_csv("nodes/faint-nitrogen-stars-low-mass/candidates.csv"); cn=c[(c.cnz>4)&(c["cls"]!="not grey")].source_id
def uvw(d): s=SkyCoord(ra=d.ra.values*u.deg,dec=d.dec.values*u.deg,distance=1000/d.parallax.values*u.pc,pm_ra_cosdec=d.pmra.values*u.mas/u.yr,pm_dec=d.pmdec.values*u.mas/u.yr,radial_velocity=d.radial_velocity.values*u.km/u.s).galactic; v=s.velocity; return np.c_[v.d_x.value+11.1,v.d_y.value+12.2,v.d_z.value+7.3]
k=a[a.source_id.isin(cn)]; o=a[a.rs.abs()<.12]; g=[]
for r in k.itertuples(): q=o[(abs(o.bp_rp-r.bp_rp)<.05)&(abs(o.mh-r.mh)<.1)&(abs(np.log(o.dist/r.dist))<.3)]; g.append(q.sample(min(200,len(q)),random_state=1))
g=pd.concat(g); V=uvw(k); O=uvw(g); print(len(k),"stars; U V W spread",V.std(0,ddof=1).round(1),"V mean",V[:,1].mean().round(1),"W mean",V[:,2].mean().round(1),"| ordinary",len(g),O.std(0).round(1),"V mean",O[:,1].mean().round(1),"| robust W",round(1.48*np.median(abs(V[:,2]-np.median(V[:,2]))),1),round(1.48*np.median(abs(O[:,2]-np.median(O[:,2]))),1)); rng=np.random.default_rng(0); print("chance of a spread as large",np.mean([O[rng.integers(0,len(O),len(k)),2].std(ddof=1)>=V[:,2].std(ddof=1) for _ in range(5000)]))
print(pd.DataFrame(np.c_[k.source_id.astype(str),V.round(0)]).to_string())
