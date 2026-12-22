import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
for de in ('de440.bsp','de442.bsp'):
    e=E.Eph(de); seg=e.k[0,10]; init,intlen,rs,n=seg.daf.read_array(seg.end_i-3,seg.end_i); intlen/=86400; print(de,'interval d',intlen)
    j0=init/86400+2451545.0; k=np.arange(int((E.JD0+1690-j0)/intlen),int((E.JD0+3650-j0)/intlen),4); tc=j0+intlen*(k+.5)-E.JD0+18.8/86400
    h=intlen*0.2
    def sunp(t): return e.sunearth(t)[0]
    t=tc; acc=(-sunp(t+2*h)-sunp(t-2*h)+16*sunp(t+h)+16*sunp(t-h)-30*sunp(t))/(12*h*h)
    sun,pl=e.planets(t); ast=e.asteroids(t,sun)
    def pull(p,gm): d=p-sun; r=np.sqrt((d**2).sum(0)); return gm*d/r**3
    A=sum(pull(ast[i],e.gma[i]) for i in range(len(e.gma))); S=sum(pull(pl[i],E.GMPL[i]) for i in range(10))
    u=E.AU*1e3/86400**2; D=(acc-S-A)*u*1e13
    print(np.round(np.c_[t,D.T,(A*u*1e13).T],2)[::3]); print('median',np.median(D,axis=1))
