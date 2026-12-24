"""G1, frozen test on the clean fresh sample (targ3: wider GAMS list outside the first sample). thirdfresh3.py forecast | open   (forecast never reads near_3)"""
import sys,numpy as np,pandas as pd,thirdcount as T
from scipy.spatial import cKDTree;from scipy.stats import gamma,poisson,binom
from astropy.coordinates import SkyCoord;import astropy.units as U
D=T.D;t=pd.read_parquet(D+'targ1.parquet');f=pd.read_parquet(D+'targ3.parquet');f['MG']=f.phot_g_mean_mag+5*np.log10(f.plx/100)
def X(d,MG):
    b=SkyCoord(d.ra.values*U.deg,d.dec.values*U.deg).galactic.b.deg;return np.c_[np.log10(1000/d.plx.values)/.05,MG/.4,np.abs(b)/15]
n1=T.pairs(t,'1');n1['ev']=n1.em*4.7405/t.plx.values[n1.i.values];z1=T.good(n1,1.);z1=z1[z1.ev<1];s=n1[n1.self&(n1.f==0)].sort_values('th').drop_duplicates('i');G1=np.full(len(t),np.nan);G1[s.i.values]=s.raw_g_mean_mag.values
XO=X(t,G1+5*np.log10(t.plx.values/100));oi=np.flatnonzero((t.grp=='ord').values&np.isfinite(XO).all(1));tr=cKDTree(XO[oi]);XF=X(f,f.MG.values);ok=np.isfinite(XF).all(1)&(f.MG>3)
def expect(k,lo,hi):
    y=z1[z1.sep.between(lo,hi)];has=np.zeros(len(t));has[y[y.f==0].i.unique()]=1;ch=np.bincount(y[y.f>0].i.values,minlength=len(t))/8;r,j=tr.query(XF[k],100);w=np.bincount(j.ravel(),minlength=len(oi))/100;return (w*(has-ch)[oi]).sum(),(w*ch[oi]).sum(),np.median(r)
hv=(ok&(f.grp=='heavy3')).values;lt=(ok&(f.grp=='light3')).values;e=f.eccentricity.values
if sys.argv[1]=='open':n=T.pairs(f,'3');n['ev']=n.em*4.7405/f.plx.values[n.i.values];z=T.good(n,1.);z=z[z.ev<1];R={}
for nm,k in(('PRIMARY heavy',hv),('light, no light test',lt),('heavy, e > 0.4',hv&(e>.4)),('heavy, 1.2 to 2.5',hv&(f.m2>1.2).values),('heavy, significance > 10',hv&(f.significance>10).values),('heavy, p_tr < 0.01',hv&(f.p_tr<.01).values)):
    for lo,hi in(((0,1e4),(0,2000),(2000,1e4)) if nm in('PRIMARY heavy','light, no light test') else ((0,1e4),)):
        E,c,r=expect(k,lo,hi);l=f'{nm:26s} {lo:5.0f}-{hi:5.0f} AU stars {k.sum():5d} expected {E:5.1f} chance {c:.2f} match radius {r:.2f}'
        if sys.argv[1]=='open':
            y=z[k[z.i.values]&z.sep.between(lo,hi)];N=y[y.f==0].i.nunique();c2=max((y.f>0).sum()/8,c/2);L=gamma.ppf(.025,N) if N else 0;h=gamma.ppf(.975,N+1);R[nm,lo,hi]=(N,E,c2);l+=f' | FOUND {N} own chance {c2:.2f} R {(N-c2)/E:.2f} ({max(L-c2,0)/E:.2f} to {(h-c2)/E:.2f}) P(N or fewer | R 1) {poisson.cdf(N,E+c2):.2g}'
        else:
            m=max([a for a in range(400) if poisson.cdf(a,E+c)<.00135],default=-1);l+=f' | 3 sigma needs {m} or fewer; chance of that for true R 0.2, 0.4, 0.56: '+' '.join(f'{poisson.cdf(m,q*E+c):.2f}' for q in(.2,.4,.56))
        print(l)
if sys.argv[1]=='open':
    a,b=R['PRIMARY heavy',0,1e4],R['light, no light test',0,1e4];print('heavy against light directly: P(so few heavy) %.3g'%binom.cdf(a[0],a[0]+b[0],a[1]/(a[1]+b[1])))
    y=z[(z.f==0)&hv[z.i.values]].copy();y['host']=f.source_id.values[y.i];y['m2']=f.m2.values[y.i];y['e']=e[y.i];y['dv']=y.dm*4.7405/f.plx.values[y.i];y['ve']=y.vesc*4.7405/f.plx.values[y.i];print(y[['host','source_id','m2','e','sep','th','raw_g_mean_mag','dv','ev','ve']].round(2).to_string())
