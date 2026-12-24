"""G1, frozen test on fresh stars: DR4 orbits with A > 0.6 that are not in the first sample, no light test. thirdfresh.py forecast | open   (forecast reads only the stars' own rows of near_2, never a neighbour)"""
import sys,numpy as np,pandas as pd,thirdcount as T
from scipy.spatial import cKDTree;from scipy.stats import gamma,poisson
from astropy.coordinates import SkyCoord;import astropy.units as U
D=T.D;u=pd.read_parquet(D+'targ2.parquet');t=pd.read_parquet(D+'targ1.parquet');O=t[t.grp=='ord']
f=u[(u.grp=='fresh')&~u.source_id.isin(t.source_id)].copy()
import glob
own=[] # brightness of the stars themselves; rows of neighbours are dropped file by file and never counted here
ids=set(f.source_id)
for q in glob.glob(D+'near_2/*.parquet'):
    x=pd.read_parquet(q);x=x[(x.k%10==0)&x.source_id.isin(ids)&(u.source_id.values[(x.k//10).astype(int).values]==x.source_id.values)] if len(x) else x
    if len(x):own.append(x)
own=pd.concat(own).drop_duplicates('source_id').set_index('source_id').raw_g_mean_mag;f['G']=f.source_id.map(own).astype(float);print('fresh stars with their own brightness',f.G.notna().sum(),'of',len(f))
f['MG']=f.G+5*np.log10(f.plx/100)
# host mass on the main sequence from M_G (dark companion), then m2 from A = m2/(m1+m2)^(2/3)
f['m1']=np.interp(f.MG,[3.,3.6,4.2,4.8,5.4,6.1,6.8,7.6,8.4,9.5,11.],[1.35,1.22,1.10,1.0,.92,.83,.75,.67,.60,.48,.3]);x=np.full(len(f),1.)
for _ in range(60):x=f.A.values*(f.m1.values+x)**(2/3)
f['m2']=x;f['relplx']=f.ep/f.plx
base=f.MG.between(3,10)&f.period.between(50,2000)&(f.relplx<.1)&(f.significance>5.2);good=base&(f.significance>12)&(f.eccentricity_error<.15)
e=f.eccentricity;H=f.m2.between(1.2,2.5)|(f.m2.between(.95,1.2)&(e>.25))
hv=good&H;ctl=good&f.m2.between(.6,.95)
def X(d,G):
    b=SkyCoord(d.ra.values*U.deg,d.dec.values*U.deg).galactic.b.deg;return np.c_[np.log10(1000/d.plx.values)/.05,(G+5*np.log10(d.plx.values/100))/.4,np.abs(b)/15]
n1=T.pairs(t,'1');n1['ev']=n1.em*4.7405/t.plx.values[n1.i.values];z1=T.good(n1,1.);z1=z1[z1.ev<1];oi=np.flatnonzero((t.grp=='ord').values)
s=n1[n1.self&(n1.f==0)].sort_values('th').drop_duplicates('i');G1=np.full(len(t),np.nan);G1[s.i.values]=s.raw_g_mean_mag.values;XO=X(t,G1);oi=oi[np.isfinite(XO[oi]).all(1)];tr=cKDTree(XO[oi])
def expect(k,lo=0,hi=1e4):
    y=z1[z1.sep.between(lo,hi)];has=np.zeros(len(t));has[y[y.f==0].i.unique()]=1;ch=np.bincount(y[y.f>0].i.values,minlength=len(t))/8
    q=X(f[k],f.G[k].values);q=q[np.isfinite(q).all(1)];r,j=tr.query(q,100);w=np.bincount(j.ravel(),minlength=len(oi))/100;return (w*(has-ch)[oi]).sum(),(w*ch[oi]).sum(),np.median(r),len(q)
GR=(('PRIMARY heavy',hv),('  heavy, 1.2 to 2.5',hv&(f.m2>1.2)),('  heavy, e > 0.4',hv&(e>.4)),('  heavy, looser quality',base&H),('CONTROL 0.6 to 0.95',ctl))
if __name__=='__main__':
    print('fresh',len(f),'usable',base.sum(),'good',good.sum(),'| m2 quantiles',np.nanquantile(f.m2[good],[.1,.5,.9]).round(2),'| periods',np.nanquantile(f.period[hv],[.1,.5,.9]).round())
    if sys.argv[1]=='open':
        n=T.pairs(u,'2');n=n[n.i.isin(np.flatnonzero((u.grp=='fresh').values))];n['ev']=n.em*4.7405/u.plx.values[n.i.values];z=T.good(n,1.);z=z[z.ev<1];pos=pd.Series(np.arange(len(u)),index=u.index)
    for nm,k in GR:
        for lo,hi in(((0,1e4),(0,2000),(2000,1e4)) if 'PRIM' in nm or 'CONT' in nm else ((0,1e4),)):
            E,c,r,m=expect(k,lo,hi);l=f'{nm:26s} {lo:5.0f}-{hi:5.0f} AU stars {k.sum():5d} ({m} matched, distance {np.median(1000/f.plx[k]):.0f} pc) expected {E:6.1f} chance {c:.2f}'
            if sys.argv[1]=='open':
                w=set(pos[f.index[k]].values);y=z[z.i.isin(w)&z.sep.between(lo,hi)];N=y[y.f==0].i.nunique();c2=(y.f>0).sum()/8;L=gamma.ppf(.025,N) if N else 0;h=gamma.ppf(.975,N+1);l+=f' | FOUND {N} own chance {c2:.2f} R {(N-c2)/E:.2f} ({(L-c2)/E:.2f} to {(h-c2)/E:.2f}) P(N or fewer | R 1) {poisson.cdf(N,E+c2):.2g}'
            else:l+=' | P(sign at 3 sigma) for true R 0.2, 0.4, 0.56: '+' '.join(f'{poisson.cdf(max([a for a in range(400) if poisson.cdf(a,E+c)<.00135],default=-1),R*E+c):.2f}' for R in(.2,.4,.56))
            print(l)
