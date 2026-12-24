"""Audit of faint-nitrogen-stars-low-mass: does CN leak into the gravity scale? Own numbers from the node's reduced spectra."""
import sys,glob,numpy as np,pandas as pd
N='nodes/faint-nitrogen-stars-low-mass/';sys.path.insert(0,N+'lib');import spec
M=np.load(N+'lib/model.npz');print({k:M[k].shape for k in M.files})
S=pd.read_parquet(N+'stars.parquet');C=pd.read_csv(N+'candidates.csv')
Z=pd.concat([pd.read_parquet(f) for f in glob.glob(N+'raw/spec_*.parquet')]).drop_duplicates('source_id');p=pd.concat([pd.read_parquet(f) for f in glob.glob(N+'raw/par*_5886.parquet')]);Z=Z.merge(p,on='source_id').merge(S[['source_id','rs','r0','dg']],on='source_id')
Y=Z[[f'c{q}' for q in range(52)]].values.astype(float);A=Y-spec.P(Z.bp_rp,Z.mh,Z.alphafe)@M['cnref'];amp=A@M['cnv']-M['cnmd'];Z['amp']=amp;Z['cnz']=amp/M['cnS'][np.digitize(Z.snm,M['cned'])]
b=np.digitize(Z.snm,M['gsn'])-1;B=Y-spec.P(Z.bp_rp,Z.mh,Z.alphafe)@M['gref'];Z['g']=np.einsum('ij,ij->i',M['gP'][b,0],B-M['gmu'][b])
can=Z.source_id.isin(C.source_id);o=(Z.rs.abs()<.12)&(Z.r0.abs()<.12)&~can&Z.dg.notna();print('ordinary with spectrum',o.sum(),'candidates',can.sum())
for lo,hi in((20,40),(40,70),(70,400)):
    k=o&Z.sn.between(lo,hi)&Z.bp_rp.between(.85,1.15);x=Z[k];s=np.polyfit(x.amp,x.g,1);print(f'S/N {lo}-{hi}: n {k.sum()} slope of gravity on CN amplitude {s[0]:.3g}, r {np.corrcoef(x.amp,x.g)[0,1]:.3f}; cn amp sd {x.amp.std():.3g}')
c=Z.merge(C[['source_id','cls']],on='source_id');n=c[(c.cnz>4)&(c.cls!='not grey')&(c.bp_rp<=1.15)];print('nitrogen-rich amp',n.amp.round(3).tolist(),'g',n.g.round(3).tolist(),'rs',n.rs.round(2).tolist())
# response: difference spectrum (52 numbers) of the nitrogen-rich against matched ordinary, removal of the CN direction from the gravity filter
k=o&(Z.sn>40)&Z.bp_rp.between(.85,1.15)
hi=Z[k&(Z.cnz>2.)];lo=Z[k&Z.cnz.between(-1,1)];print('ordinary CN>2:',len(hi),'gravity',round(hi.g.median(),3),'+-',round(1.25*hi.g.std()/len(hi)**.5,3),'CN amp',round(hi.amp.median(),3),'| CN~0:',len(lo),round(lo.g.median(),3),'amp',round(lo.amp.median(),3))
print(Z[k].groupby(pd.cut(Z.cnz[k],[-9,-2,-1,0,1,2,3,9])).agg(n=('g','size'),g=('g','median'),amp=('amp','median'),r0=('r0','median'),mh=('mh','median')).round(3))
# the faint ones without CN
u=c[(c.cls!='not grey')&(c.bp_rp<=1.15)&(c.cnz<3)];print('faint, weak CN: n',len(u),'g',u.g.round(2).tolist(),'expected',(.4*u.rs).round(2).tolist(),'cnz',u.cnz.round(1).tolist())
Z.to_parquet('data/dynamics/third/../audit_n.parquet')
