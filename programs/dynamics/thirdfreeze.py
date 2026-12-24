"""Choices for the third star count made on ordinary pairs and light companions only, and forecasts for the heavy groups. Heavy rows are used for their own orbit data, their shifted fields (chance pairs) and nothing else."""
import numpy as np,pandas as pd,thirdcount as T
from scipy.spatial import cKDTree;from scipy.stats import poisson
from astropy.coordinates import SkyCoord;import astropy.units as U
D=T.D;t=pd.read_parquet(D+'targ1.parquet');H,L,S=T.split(t);O=(t.grp=='ord').values;n=T.pairs(t,'1');n=n[~(H|S)[n.i.values]|(n.f>0)|n.self];dis=1000/t.plx.values
n['ev']=n.em*4.7405/t.plx.values[n.i.values]
ap=n[n.self&(n.f==0)].sort_values('th').drop_duplicates('i');G=np.full(len(t),np.nan);G[ap.i.values]=ap.raw_g_mean_mag.values;b=SkyCoord(t.ra.values*U.deg,t.dec.values*U.deg).galactic.b.deg
X=np.c_[np.log10(dis)/.05,(G+5*np.log10(t.plx.values/100))/.4,np.abs(b)/15];ix=np.flatnonzero(O);tr=cKDTree(X[ix]);R,J=tr.query(X[H],100);w=np.zeros(len(t));w[ix]=np.bincount(J.ravel(),minlength=len(ix))/100
print('1. motion limit, real close pairs (1 to 6 arcsec, parallax agrees) around ordinary pairs: share inside the limit');q=n[O[n.i.values]&n.th.between(1,6)&(abs(n.dp)<3)&~n.self&(n.raw_g_mean_mag<20.5)&(n.sep<1e4)&(n.em<1.5)].copy();P=t.P.values[q.i.values];e=t.eccentricity.values[q.i.values];z=1/t.plx.values[q.i.values]*1000
for nm,k in(('all',P>0),('P<2 yr',P<2),('P 2-4',(P>=2)&(P<4)),('P>4',P>=4),('e>.5, P>3',(e>.5)&(P>3)),('400-1500 pc',z>400),('800-1500 pc',z>800)):
    a=q[k];r=a.dm/a.lim;f=lambda lo,hi:((a.f==0)&(r>lo)&(r<=hi)).sum()-((a.f>0)&(r>lo)&(r<=hi)).sum()/8
    print(f'   {nm:12s}: inside {f(0,1):6.0f}  1 to 1.5 limits {f(1,1.5):5.1f}  1.5 to 3 {f(1.5,3):5.1f} (chance removed; real pairs lost at most {100*max(f(1,3),0)/max(f(0,3),1):.0f}%)')
print('2. quality cut on the speed error, range, inner limit: expected (net) and chance for the heavy sample from ordinary pairs; chance from the heavy stars own shifted fields')
for inner in(1.,1.5):
    for out in(5e3,1e4):
        for ev in(9e9,3.,2.,1.,.6):
            y=T.good(n,inner);y=y[(y.sep<out)&(y.ev<ev)];h=np.zeros(len(t));h[y[y.f==0].i.unique()]=1;c=np.bincount(y[y.f>0].i.values,minlength=len(t))/8;E=(w*h).sum()-(w*c).sum();own=c[H].sum();print(f'   inner {inner} out {out:.0f} speed error < {ev if ev<100 else 0}: E {E:.1f} chance {(w*c).sum():.2f} own {own:.2f}  E/sqrt(E+own) {E/np.sqrt(E+own):.2f}')
m=t[H];known=m.source_id==312030271703261440;print('3. known system inside the sample:',known.sum(),m[known][['m2','eccentricity','P','p_dark_A','p_dark_B']].values.tolist(),'| ELG-37 host 1485978183845369856 inside:',(m.source_id==1485978183845369856).sum())
pd.DataFrame(dict(i=np.flatnonzero(H))).to_parquet(D+'heavy_i.parquet')
