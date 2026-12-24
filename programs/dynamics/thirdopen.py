"""Third stars around heavy dark companions, frozen count. thirdopen.py forecast | open   (forecast removes every unshifted neighbour of a heavy star before anything is counted)"""
import sys,numpy as np,pandas as pd,thirdcount as T
from scipy.spatial import cKDTree;from scipy.stats import poisson,gamma
from astropy.coordinates import SkyCoord;import astropy.units as U
mode=sys.argv[1];D=T.D;INNER,EV=1.,1.;KNOWN=312030271703261440
t=pd.read_parquet(D+'targ1.parquet');H,L,S=T.split(t);O=(t.grp=='ord').values;n=T.pairs(t,'1');n['ev']=n.em*4.7405/t.plx.values[n.i.values];self_=n[n.self&(n.f==0)].sort_values('th').drop_duplicates('i')
if mode!='open':n=n[~(H|S)[n.i.values]|(n.f>0)]
dis=1000/t.plx.values;G=np.full(len(t),np.nan);G[self_.i.values]=self_.raw_g_mean_mag.values;b=SkyCoord(t.ra.values*U.deg,t.dec.values*U.deg).galactic.b.deg
X=np.c_[np.log10(dis)/.05,(G+5*np.log10(t.plx.values/100))/.4,np.abs(b)/15];ix=np.flatnonzero(O);tr=cKDTree(X[ix])
z=T.good(n,INNER);z=z[z.ev<EV];real=z[z.f==0];has=np.zeros(len(t));has[real.i.unique()]=1;ch=np.bincount(z[z.f>0].i.values,minlength=len(t))/8
p=np.fmax(t.p_dark_A.fillna(0),t.p_dark_B.fillna(0)).values;e=t.eccentricity.values;m=t.m2.values;K=(t.source_id==KNOWN).values
GR={'heavy sample (rule 1)':(H,.07),'0.95 to 1.2, e > 0.25':(H&(m<1.2),.026),'1.2 to 1.5':(H&(m>=1.2)&(m<1.5),.07),'1.5 to 2.5':(H&(m>=1.5),.07),'1.2 to 2.5, e > 0.25':(H&(m>=1.2)&(e>.25),.07),'side: 0.95 to 1.2, e < 0.25':(S&(m>=.95)&(m<1.2)&(e<=.25),.35),'side: 0.85 to 0.95':(S&(m<.95),np.nan),'side: above 2.5':(S&(m>2.5),np.nan),'light 0.45 to 0.85':(L,np.nan)}
for nm,(g,sv) in GR.items():
    if not g.sum():continue
    w=np.bincount(tr.query(X[g],100)[1].ravel(),minlength=len(ix))/100;a=(w*has[ix]).sum()-(w*ch[ix]).sum();se=np.sqrt((w**2*has[ix]).sum());c=max(ch[g].sum(),(w*ch[ix]).sum()/2);imp=((1-p)[g]).mean()*a
    if mode!='open' and nm[:5]!='light':
        s=f'untouched {a+c:.1f}, at R 0.33 {.33*a+c:.1f}'+(f', sudden event at most {sv*a+c+imp:.1f}' if sv==sv else '');lim=poisson.isf(.0027,sv*a+c+imp)+1 if sv==sv else np.nan;print(f'{nm}: {g.sum()} stars, E {a:.1f} +- {se:.1f}, chance {c:.2f}, impostors {imp:.2f}; expected N: {s}; sudden event rejected from N = {lim}; untouched R 1 rejected up to N = {[k for k in range(60) if poisson.cdf(k,a+c)<.0027][-1:] }, R 0.33 rejected up to {[k for k in range(60) if poisson.cdf(k,.33*a+c)<.0027][-1:]}');continue
    N=int(has[g].sum())
    for tag,N1 in (('',N),(' without the known one',N-int(has[g&K].sum()))):
        if tag and N1==N:continue
        lo,hi=(gamma.ppf(.025,N1) if N1 else 0),gamma.ppf(.975,N1+1);txt=f' | P(N or more | sudden) {poisson.sf(N1-1,sv*a+c+imp):.2g}' if sv==sv else ''
        print(f'{nm}{tag}: {g.sum()} stars, FOUND {N1}, E {a:.1f} +- {se:.1f}, chance {c:.2f}: R = {(N1-c)/a:.2f} (95%: {max(lo-c,0)/a:.2f} to {(hi-c)/a:.2f}){txt} | P(N or fewer | untouched) {poisson.cdf(N1,a+c):.2g}, | R 0.33) {poisson.cdf(N1,.33*a+c):.2g}, P(N or more | R 0.33) {poisson.sf(N1-1,.33*a+c):.2g}')
if mode=='open':
    r=real[H[real.i.values]|S[real.i.values]].copy();r['heavy']=H[r.i.values]
    for k in('source_id','m1','m2','P','eccentricity','plx','p_dark_A','p_dark_B','dist'):r['h_'+k]=t[k].values[r.i.values]
    r.to_parquet(D+'found.parquet')
