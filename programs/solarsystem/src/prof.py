import sys; sys.path.insert(0,'programs/solarsystem/src')
from longtab import *
import core as K1, core2, core3
T=LTab(8.); O=np.load('data/solarsystem/eph/lib.npy',mmap_mode='r'); k0=1019; x=O[500,127,:3].copy(); v=O[500,127,3:6].copy(); n=T.n; ex=np.zeros((n*8,3,3))+9; g=np.full(3,1e-20); cm=np.array([0],dtype=np.int64)
Y=(np.zeros((n,3,10)),np.zeros((n,3,10)),np.zeros((n,8,3,10)))
for M in (core2,core3):
    for dv in (False,True):
        for _ in range(3): t=time.time(); M.integrate(x,v,k0,0,n,8.,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,-1,np.zeros(3),0,ex,g,cm,10,dv,T.X0,T.V0,T.F,*Y); t=time.time()-t
        print(M.__name__,dv,round(t,3),T.X0[-1])
