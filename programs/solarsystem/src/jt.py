import sys; sys.path.insert(0,'programs/solarsystem/src')
import joint as J, numpy as np, os
b,out=int(sys.argv[1]),sys.argv[2]; ids=[int(a) for a in sys.argv[3:]]; f0=f'data/solarsystem/fit/b{b:02d}.npz'; rec=np.load(f0)['rec']
if len(ids)==1 and ids[0]<0: k=np.flatnonzero((rec[:,3]>18)&(rec[:,1]>0)&(rec[:,4]<4)); k=np.sort(np.random.default_rng(5).choice(k,-ids[0],replace=False))
else: k=np.flatnonzero(np.isin(rec[:,1],ids))
sub=rec[k]; J.OUT=out+'/'; os.makedirs(out,exist_ok=True); TT=J.setup(); real=np.load
class Z(dict): pass
def ld(f,*a,**kw): return dict(rec=sub) if f==f0 else real(f,*a,**kw)
J.np.load=ld; ob=J.objects
J.objects=lambda b:ob(b,ids=[int(a) for a in sub[:,0]])
J.main(b,TT)
