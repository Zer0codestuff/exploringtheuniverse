import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
e=E.Eph(); t=np.arange(1700,3650,150.); h=4.
def sunp(t): return e.sunearth(t)[0]
acc=(-sunp(t+2*h)-sunp(t-2*h)+16*sunp(t+h)+16*sunp(t-h)-30*sunp(t))/(12*h*h)
sun,pl=e.planets(t); ast=e.asteroids(t,sun)
def pull(p,gm): d=p-sun; r=np.sqrt((d**2).sum(0)); return gm*d/r**3
S=sum(pull(pl[i],E.GMPL[i]) for i in range(10)); A=sum(pull(ast[i],e.gma[i]) for i in range(len(e.gma)))
u=E.AU*1e3/86400**2
D=(acc-S-A)*u
print('sun acc',np.linalg.norm(acc*u,axis=0)[:3]); print('residual m/s2 (cols x,y,z), asteroids part norm'); print(np.c_[t,D.T,np.linalg.norm(A*u,axis=0)])
big=e.ids>2000900; print((e.ids>2090000).sum())
for i in range(10): 
    p=pull(pl[i],E.GMPL[i])*u; print(E.PL[i],np.round((D*p).sum()/(p*p).sum(),9))
