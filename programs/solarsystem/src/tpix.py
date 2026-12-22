import sys; sys.path.insert(0,'programs/solarsystem/src')
from joint import *
r=np.random.default_rng(0); n=3000000; ra=r.uniform(0,2*np.pi,n); de=np.arcsin(r.uniform(-1,1,n))
@nb.njit
def go(ra,de):
    a=10**9;b=-1
    for i in range(len(ra)):
        p=ringpix(ra[i],de[i]); a=min(a,p);b=max(b,p)
    return a,b
print(go(ra,de), 12*64*64); g=np.loadtxt('data/solarsystem/mpcbulk/debias/tiles.dat',comments='!',usecols=(0,1,2)); m=np.array([ringpix(a%(2*np.pi),d) for _,a,d in g]); print('tile centres matched',(m==np.arange(len(g))).mean(),len(g))
