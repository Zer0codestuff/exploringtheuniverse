import sys; sys.path.insert(0,'programs/solarsystem/src')
import cProfile,pstats
from joint import *
TT=setup(); T,T2,L,ref,G=TT; rec=np.load('data/solarsystem/fit/b00.npz')['rec']; w=rec[(rec[:,3]>20)&(rec[:,1]>0)][3000:3060]; ob=[(s,mk(T.eph,q)) for s,m,q in objects(0,ids=[int(a) for a in w[:,0]])]
def go():
    c=0
    for s,o in ob:
        r=w[w[:,0]==s][0]; a=joint(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T2,L,G,G.get(int(r[1]))); c+=a[6]==2
    print('2d',c,len(ob))
go(); p=cProfile.Profile(); p.enable(); go(); p.disable(); pstats.Stats(p).sort_stats('tottime').print_stats(14)
