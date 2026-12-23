"""Rate of unmatched movers against distance from the Magellanic Clouds, Galactic latitude, crowding and scan density. Known transits with the same limits are the comparison (same pipeline, same sky)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; D='data/solarsystem/unk/'; T0=2526.
from astropy.coordinates import SkyCoord; import astropy.units as U
from scipy.stats import chi2
k=pd.read_parquet(D+'known_tr.parquet'); s=pd.read_parquet(D+'src.parquet').drop_duplicates('source_id').set_index('source_id'); k=k[k.source_id.map(s.type).eq(3)&(k.g>19.5)]
c=pd.read_csv(D+'census.csv').set_index('source_id'); o=pd.read_parquet(D+'type5.parquet'); u=o.dropna(subset=['ra']).groupby(['source_id','transit_id']).agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean'),g=('g_mag','mean')).reset_index()
u=u[u.source_id.map(c.cls).str.startswith('real')&(u.t>T0)]; u=u[~u.source_id.isin([-4164632357,-4161343285,-4172281477,-4171251926])]; u['known']=u.source_id.isin(c.index[c.A|c.B])|u.source_id.isin([-4162401559,-4163320937]); u['g']=u.g.fillna(u.source_id.map(c.G)); u=u[u.g>19.5]
L=SkyCoord(80.89,-69.76,unit='deg'); S=SkyCoord(13.19,-72.83,unit='deg')
for z in (k,u):
    q=SkyCoord(z.ra.values,z.dec.values,unit='deg'); z['b']=np.abs(q.galactic.b.deg); z['lmc']=np.minimum(q.separation(L).deg,q.separation(S).deg); z['lat']=q.barycentrictrueecliptic.lat.deg
def pois(n,a): return chi2.ppf(.16,2*n)/2 if n else 0,chi2.ppf(.84,2*n+2)/2
def tab(K,V,v,bins,t):
    print(t); 
    for a,b in zip(bins[:-1],bins[1:]):
        x=K[(K[v]>=a)&(K[v]<b)]; y=V[(V[v]>=a)&(V[v]<b)]; n=y[~y.known].source_id.nunique(); m=y[y.known].source_id.nunique(); lo,hi=pois(n,0); f=1e5/max(len(x),1)
        print(f'  {a:6.1f} {b:6.1f} known tr {len(x):7d} unmatched src {n:3d} tr {(~y.known).sum():3d} later id src {m:3d} | src per 1e5 {n*f:8.1f} ({lo*f:.1f} to {hi*f:.1f})')
tab(k,u,'lmc',[0,5,10,15,20,30,45,60,180],'distance from the nearer Cloud, all sky')
so=lambda z:z[z.dec<-30]; tab(so(k),so(u),'lmc',[0,5,10,15,20,30,45,180],'same, dec < -30'); tab(so(k),so(u),'b',[0,10,20,30,40,60,90],'Galactic latitude, dec < -30'); tab(k,u,'b',[0,5,10,20,30,45,60,90],'Galactic latitude, all sky')
f=lambda z:z[(z.lmc>12)&(z.b>15)]; tab(f(k),f(u),'dec',[-90,-60,-45,-30,-15,0,30,90],'declination, without the Clouds (12 deg) and the plane (15 deg)'); tab(f(k),f(u),'lat',[-90,-30,-20,-10,0,10,20,30,90],'ecliptic latitude, same')
u.to_csv(D+'movers_tr.csv',index=False); print(u[~u.known].source_id.nunique())
