"""Trajectory library of all asteroids above 10 km that are not among the 373 perturbers: collocation coefficients on the 8 d grid."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
T=Tab(8.); idn=T.ids-2000000
c=duckdb.connect(); c.execute("SET memory_limit='1GB'")
d=c.sql("""with p as (select distinct on (number) number,name,D,H,a,pV,tax,cplx,mass from 'data/solarsystem/cat/phys.parquet' where (D>10 or (D is null and H<12.8)) and a between 1.7 and 4.2)
 select p.*,s.epoch_state_vector ep,s.h_state_vector sv from p join (select number_mp,epoch_state_vector,h_state_vector from 'data/solarsystem/src/*.parquet' where h_state_vector is not null) s on s.number_mp=p.number order by number""").df()
d=d[~d.number.isin(idn)].reset_index(drop=True); print(len(d))
L=np.lib.format.open_memmap('data/solarsystem/eph/lib.npy','w+',dtype='f8',shape=(len(d),T.n,30))
rho=[]; Dk=[]
for i,r in enumerate(d.itertuples()):
    k0=int(np.clip(round((r.ep-T.t0)/T.h),1,T.n-1)); tg=T.t0+k0*T.h; sv=np.array(r.sv); x,v=kepler_step(sv[:3],sv[3:],tg-r.ep); s_,vs,_,_=T.eph.sunearth(np.array([tg]))
    # refine: integrate back to the DR4 epoch and correct once (two-body step neglects planets, about 1e-7 au)
    K.integrate(x+s_[:,0],v+vs[:,0],k0,0,T.n,T.h,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,-1,np.zeros(3),0.,False,T.X0,T.V0,T.F,T.Y0,T.W0,T.FY)
    p=np.zeros(3); K.dense(r.ep,T.t0,T.h,k0,T.X0,T.V0,T.F,p); sp=T.eph.sunearth(np.array([r.ep]))[0][:,0]; dx=sv[:3]-(p-sp)
    K.integrate(x+dx+s_[:,0],v+vs[:,0],k0,0,T.n,T.h,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,-1,np.zeros(3),0.,False,T.X0,T.V0,T.F,T.Y0,T.W0,T.FY)
    # store everything as forward steps: convert backward steps by evaluating at the left edge
    X=np.zeros((T.n,3));V=np.zeros((T.n,3)); F=T.F.copy(); F[:k0]=T.F[:k0,::-1]
    X[k0:]=T.X0[k0:];V[k0:]=T.V0[k0:]
    b1,b2=K.b1_,K.b2_; h=-T.h
    X[:k0]=T.X0[:k0]+h*T.V0[:k0]+h*h*np.einsum('j,kjd->kd',b2,T.F[:k0]); V[:k0]=T.V0[:k0]+h*np.einsum('j,kjd->kd',b1,T.F[:k0])
    L[i,:,:3]=X;L[i,:,3:6]=V;L[i,:,6:]=F.reshape(T.n,24)
    D=r.D if r.D==r.D else 1329/np.sqrt(.1)*10**(-.2*r.H); cx=str(r.cplx) if r.cplx is not None else ''
    ro=1.6 if cx[:1] in 'CPDBGT' and cx else 2.7 if cx[:1] in 'SVQAKLOR' and cx else 3.5 if cx[:1] in 'MXE' and cx else 2.0
    if cx=='nan' or cx=='None': ro=2.0
    rho.append(ro); Dk.append(D)
d['Dk']=Dk; d['rho']=rho; d['gm']=6.6743e-11*4/3*np.pi*(np.array(Dk)*500)**3*np.array(rho)*1e3*86400**2/(E.AU*1e3)**3
d.drop(columns=['sv']).to_parquet('data/solarsystem/eph/lib.parquet'); print(d[['number','name','Dk','rho','gm']].sort_values('gm').tail(8)); print(d.cplx.value_counts().head(20))
