import sys; sys.path.insert(0,'programs/lensing'); from jaudfit import *
base=lambda h: np.c_[h.main,h.inst,60/h.b,(60/h.b)**2]
m=pd.read_parquet(OUT+'/match.parquet'); m=m.sort_values(['planet','tc']).reset_index(drop=True)
for k,n in ((2,'SATURN'),(1,'JUPITER')):
    x=m[m.planet==k].reset_index(drop=True); A=cutA(x); A['sgT']=np.sqrt((A.sg_t**2+.04**2)*np.clip(A.chi2,1,3)+A.h); T=x[(x.b>45)&(x.b<3600)&(x.ac.abs()>30)&(x.chi2<3)].reset_index(drop=True); T['sgT']=np.sqrt((T.sg_t.astype(float)**2+.04**2)*np.clip(T.chi2.astype(float),1,3)+T.h.astype(float)); print(n,len(A),len(T))
    q=lambda h:np.c_[colsA(h),h.quad]
    show('mine: y, weights',fit(A,colsA(A))); show('+ flattening free',fit(A,q(A))); Z=T.assign(sg=T.sgT); show('their y, weights, stars',fit(Z,q(Z),y=T.y0.values.astype(float))); show('  same without flattening',fit(Z,colsA(Z),y=T.y0.values.astype(float))); show('their stars and weights, my y',fit(Z,q(Z))); show('  no pull, their y',fit(Z,base(Z),y=T.y0.values.astype(float)))
d=load()
for k,n in ((2,'SATURN'),(1,'JUPITER')):
    x=d[d.planet==k]; print(n)
    for c in (0,15,35,60,90,150):
        z=x[(x.b>45)&(x.b<3600)&(x.ac.abs()>=c)&(x.chi0<3)].reset_index(drop=True); show(f'|across|>{c} with pull',fit(z,colsA(z))); show(f'|across|>{c} no pull',fit(z,base(z)))
    for nm,sel in (('clean flags',lambda h:(h.q&0xE0)==0),('within-transit chi2<2',lambda h:h.x<2),('9 CCDs',lambda h:(h.q&15)>=8),('ex=0',lambda h:h.ex==0)):
        z=cutA(x); z=z[sel(z)].reset_index(drop=True); show(nm+' pull',fit(z,colsA(z))); show(nm+' no pull',fit(z,base(z)))
