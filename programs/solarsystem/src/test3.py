import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
T=Tab(8.); T1=Tab(1.); e=E.Eph()
for i in (2000004,2000010,2000016,2000088):
  for TT in (T,T1):
    k0=int(round((2664-TT.t0)/TT.h)); t0=TT.t0+k0*TT.h
    j=list(e.ids).index(i); 
    def pos(t): 
        s,_,_,_=T.eph.sunearth(t); td=E.tcb2tdb(t); p,v=e.seg[i].compute_and_differentiate(E.JD0,td); s4=T.eph.sunearth(t); return p/E.AU*E.K+s4[0], v/E.AU+s4[1]
    p,v=pos(np.array([t0])); ka,kb=0 if TT.h>1 else 0,TT.n
    for skip in (j,):
        K.integrate(p[:,0],v[:,0],k0,ka,kb,TT.h,TT.sun,TT.vsun,TT.pl,E.GMPL,TT.ast,TT.gma,skip,np.zeros(3),0.,True,TT.X0,TT.V0,TT.F,TT.Y0,TT.W0,TT.FY)
        for t in (1700.,2100.,2660.,2700.,3100.,3600.):
            x=np.zeros(3); K.dense(t,TT.t0,TT.h,k0,TT.X0,TT.V0,TT.F,x); pp,_=pos(np.array([t])); print(i,TT.h,t,(x-pp[:,0])*E.AU,'km')
