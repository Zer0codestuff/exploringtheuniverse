"""Audit of faint-nitrogen-stars-low-mass: is 'normal gravity' forced by the selection? And does the test give the same answer for faint stars without CN?"""
import sys,numpy as np,pandas as pd
N='nodes/faint-nitrogen-stars-low-mass/';sys.path.insert(0,N+'lib');import spec
M=np.load(N+'lib/model.npz');S=pd.read_parquet(N+'stars.parquet');C=pd.read_csv(N+'candidates.csv');Z=pd.read_parquet('data/dynamics/audit_n.parquet')
print('1. whole sample, S/N > 40, colour 0.85 to 1.15: does the brightness regression already use gravity?')
T=S[S.dg.notna()&(S.sn>40)&S.bp_rp.between(.85,1.15)]
for lo,hi in((-1.6,-1.3),(-1.3,-1.),(-1,-.6),(-.6,-.3),(-.3,-.1),(-.1,.1),(.1,.2),(.2,.3),(.3,.4),(.4,.5),(.5,1.2)):
    x=T[T.r0.between(lo,hi)];y=x[~x.source_id.isin(C.source_id)];print(f'   r0 {lo:+.1f} to {hi:+.1f}: n {len(x):6d} | offset after the spectrum rs {x.rs.median():+.3f} | gravity expected {.4*x.r0.median():+.3f} found {x.dg.median():+.3f} | without candidates n {len(y)} found {y.dg.median():+.3f}, rs {y.rs.median():+.3f}')
print('2. gravity of stars that are far below the main sequence, by how much the spectrum explains');x=T[T.r0>.35].copy();x['q']=pd.cut(x.rs,[-1,.1,.2,.3,.4,.6,1.2]);print(x.groupby('q',observed=True).agg(n=('dg','size'),r0=('r0','median'),g=('dg','median'),sd=('dg','std')).round(3))
print('3. own local zero for every faint star, same recipe');Od=S[S.dg.notna()&(S.r0.abs()<.12)&(S.rs.abs()<.12)];o=[]
for r in C[(C.cls!='not grey')&(C.bp_rp<=1.15)].merge(S[['source_id','sn','dg','r0']],on='source_id',suffixes=('_c','')).itertuples():
    d=((Od.bp_rp-r.bp_rp)/.03)**2+((Od.mh-r.mh)/.08)**2+(np.log(Od.sn/r.sn)/.2)**2;l,m,h=np.percentile(Od.dg[d.nsmallest(300).index],[16,50,84]);o.append((r.cnz,r.cnpct,r.rs,r.r0,r.dg-m,(h-l)/2,r.sn))
o=pd.DataFrame(o,columns=['cnz','cnpct','rs','r0','dl','e','sn']);print(o.sort_values('cnz').round(3).to_string(index=False))
def w(k):
    x=o[k];wt=1/(x.e**2+.05**2);return f'{len(x)} stars: {(x.dl*wt).sum()/wt.sum():+.3f} +- {wt.sum()**-.5:.3f}, expected {(.4*x.rs*wt).sum()/wt.sum():+.3f}, mass ratio {10**((x.dl*wt).sum()/wt.sum()-(.4*x.rs*wt).sum()/wt.sum()):.2f}'
print('CN > 4:',w(o.cnz>4));print('CN < 3:',w(o.cnz<3));print('CN < 2:',w(o.cnz<2))
print('4. how much would the predicted magnitude move if the spectrum showed a higher gravity? response from evolved and ordinary stars with the same colour and metals')
k=(Z.sn>40)&Z.bp_rp.between(.85,1.15);Y=Z[[f'c{q}' for q in range(52)]].values.astype(float);R=Y-spec.P(Z.bp_rp,Z.mh,Z.alphafe)@M['gref'];ev=k&Z.r0.between(-1.6,-.8);od=k&(Z.r0.abs()<.1);dv=R[ev].mean(0)-R[od].mean(0);dl=.4*(Z.r0[ev].median()-Z.r0[od].median());print('evolved stars with spectrum here',ev.sum(),'gravity step',round(dl,3))
f=lambda A:spec.design(A,Z.bp_rp.values,M['m'],M['s'])@M['w'];a=f(Y)
for g in(.1,.27):print(f'   gravity +{g}: predicted magnitude moves by {np.median((f(Y+dv/dl*g)-a)[od]):+.3f} mag (needed for full use {2.5*g:+.2f})')
