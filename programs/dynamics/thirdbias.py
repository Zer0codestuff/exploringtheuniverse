"""AFTER THE OPENING: does the light test (2MASS and WISE photometry) throw out stars that have a third star nearby? Same cuts and expected numbers as thirdopen.py, sample split by the state of the light test."""
import numpy as np,pandas as pd,thirdcount as T
from scipy.spatial import cKDTree;from scipy.stats import gamma,poisson
from astropy.coordinates import SkyCoord;import astropy.units as U
D=T.D;t=pd.read_parquet(D+'targ1.parquet');O=(t.grp=='ord').values;g=(t.grp=='gams').values;n=T.pairs(t,'1');n['ev']=n.em*4.7405/t.plx.values[n.i.values];s=n[n.self&(n.f==0)].sort_values('th').drop_duplicates('i')
dis=1000/t.plx.values;G=np.full(len(t),np.nan);G[s.i.values]=s.raw_g_mean_mag.values;b=SkyCoord(t.ra.values*U.deg,t.dec.values*U.deg).galactic.b.deg;X=np.c_[np.log10(dis)/.05,(G+5*np.log10(t.plx.values/100))/.4,np.abs(b)/15];ix=np.flatnonzero(O);tr=cKDTree(X[ix])
z=T.good(n,1.);z=z[z.ev<1];m=t.m2.values;e=t.eccentricity.values;pn=t.p_dark_A.isna().values&t.p_dark_B.isna().values;pd_=((t.p_dark_A>.5)|(t.p_dark_B>.5)).values
hv=g&((m>=1.2)&(m<=2.5)|((m>=.95)&(m<1.2)&(e>.25)));lt=g&(m>=.45)&(m<=.85)
def row(nm,k,lo=0,hi=1e4):
    y=z[z.sep.between(lo,hi)];has=np.zeros(len(t));has[y[y.f==0].i.unique()]=1;ch=np.bincount(y[y.f>0].i.values,minlength=len(t))/8
    w=np.bincount(tr.query(X[k],100)[1].ravel(),minlength=len(ix))/100;E=(w*(has-ch)[ix]).sum();N=int(has[k].sum());c=max(ch[k].sum(),(w*ch[ix]).sum()/2);l=gamma.ppf(.025,N) if N else 0;h=gamma.ppf(.975,N+1);print(f'{nm:46s} {k.sum():5d} stars found {N:3d} expected {E:6.1f} chance {c:.2f} R {(N-c)/E:.2f} ({max(l-c,0)/E:.2f} to {(h-c)/E:.2f}) | P(N or fewer | R 1) {poisson.cdf(N,E+c):.2g}')
for nm,k in(('LIGHT',lt),('HEAVY (rule 1 without the light test)',hv)):
    print(nm);row('  all',k);row('  light test says dark',k&pd_);row('  no usable photometry',k&pn);row('  light test says not dark',k&~pn&~pd_)
    for lo,hi in((0,2000),(2000,1e4)):row(f'  all, {lo} to {hi:.0f} AU',k,lo,hi)
for nm,k in(('heavy 0.95 to 1.2, e > 0.25',hv&(m<1.2)),('heavy 1.2 to 1.5',hv&(m>=1.2)&(m<1.5)),('heavy 1.5 to 2.5',hv&(m>=1.5)),('0.95 to 1.2, e < 0.25',g&(m>=.95)&(m<1.2)&(e<=.25)),('0.85 to 0.95',g&(m>=.85)&(m<.95)),('heavy, e > 0.4',hv&(e>.4)),('heavy, e < 0.25',hv&(e<=.25))):row(nm,k)
# share of stars without photometry with and without a third star, by separation in arcsec, all dark companion candidates
y=z[z.f==0].drop_duplicates('i').set_index('i').th;for_=[(1,3),(3,6),(6,10),(10,60)]
print('no usable photometry: stars without third star',round(pn[g&~np.isin(np.arange(len(t)),y.index)].mean(),3),{f'{a}-{c} arcsec':(int((q:=y[(y>a)&(y<=c)&g[y.index]]).size),round(pn[q.index].mean(),2)) for a,c in for_})
