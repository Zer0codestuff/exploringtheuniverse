"""Long perturber tables 1995-01 to 2026-12 (memory mapped .npy): 8 d and 2 d grids. LTab gives the same interface as fit.Tab."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
T0,T1=-5480.,6200.
D='data/solarsystem/eph/long/'
def build(h):
    e=E.Eph('de440.bsp'); c,*_=E.coll(); n=int(round((T1-T0)/h)); gm=E.ast_gm(); segs={}
    for x in e.a.segments:
        if x.target in gm: segs.setdefault(x.target,[]).append(x)
    p=f'{D}h{h:g}_'; A=np.lib.format.open_memmap(p+'ast.npy','w+',dtype='f8',shape=(n*E.S,len(e.ids),3)); su=[];pl=[]
    for a in range(0,n,200):
        b=min(n,a+200); t=(T0+h*np.arange(a,b)[:,None]+h*c[None]).ravel(); s,q=e.planets(t); su.append(s.T);pl.append(np.moveaxis(q,2,0)); td=E.tcb2tdb(t); jd=E.JD0+td
        for j,i in enumerate(e.ids):
            o=np.full((len(t),3),np.nan)
            for g in segs[i]:
                k=(jd>=g.start_jd)&(jd<=g.end_jd)
                if k.any(): o[k]=g.compute(E.JD0,td[k])[:3].T/E.AU*E.K
            A[a*E.S:b*E.S,j]=o+s.T
    A.flush(); np.save(p+'sun.npy',np.concatenate(su)); np.save(p+'pl.npy',np.concatenate(pl)); np.savez(D+'meta.npz',ids=e.ids,gma=e.gma); print(h,A.shape,np.isnan(A[::50]).sum())
class LTab(Tab):
    def __init__(s,h,NC=22):
        p=f'{D}h{h:g}_'; m=np.load(D+'meta.npz'); s.h=float(h); s.t0=T0; s.sun=np.load(p+'sun.npy'); s.pl=np.load(p+'pl.npy'); s.ast=np.asarray(np.load(p+'ast.npy',mmap_mode='r')); s.gma=m['gma'].copy(); s.ids=m['ids']
        s.n=len(s.sun)//E.S; s.eph=E.Eph('de440.bsp',ast=False); s.vsun=s.eph.sunearth(np.array([2670.]))[1][:,0].copy(); n=s.n; S=K.S; s.X0=np.zeros((n,3)); s.V0=np.zeros((n,3)); s.F=np.zeros((n,S,3))
def ephc(eph,ids,t):
    "check helper: positions of perturbers at times t from the 8 d table by direct evaluation"
def lib():
    """trajectories of the 8295 further asteroids above 10 km on the long 8 d grid"""
    import core as K0
    T=LTab(8.); d=pd.read_parquet('data/solarsystem/eph/lib.parquet'); O=np.load('data/solarsystem/eph/lib.npy',mmap_mode='r'); n=T.n; tg=2672.; k0=int(round((tg-T.t0)/T.h)); ko=int(round((T.t0+k0*T.h-1656.)/8)); L=np.lib.format.open_memmap(D+'lib.npy','w+',dtype='f8',shape=(len(d),n,30))
    assert abs(1656+ko*8-(T.t0+k0*T.h))<1e-9
    Y=np.zeros((n,3,9));W=np.zeros((n,3,9));FY=np.zeros((n,K.S,3,9)); b1,b2=K.b1_,K.b2_; h=-T.h
    for i in range(len(d)):
        K0.integrate(O[i,ko,:3].copy(),O[i,ko,3:6].copy(),k0,0,n,T.h,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,-1,np.zeros(3),0.,False,T.X0,T.V0,T.F,Y,W,FY)
        X=T.X0.copy();V=T.V0.copy();F=T.F.copy();F[:k0]=T.F[:k0,::-1]
        X[:k0]=T.X0[:k0]+h*T.V0[:k0]+h*h*np.einsum('j,kjd->kd',b2,T.F[:k0]); V[:k0]=T.V0[:k0]+h*np.einsum('j,kjd->kd',b1,T.F[:k0])
        L[i,:,:3]=X;L[i,:,3:6]=V;L[i,:,6:]=F.reshape(n,24)
        if i%1000==0: print('lib',i,time.time(),flush=True)
    a=np.abs(L[:,k0+50,:3]-O[:,ko+50,:3]).max(); print('check vs short library (au)',a)
if __name__=='__main__':
    import pandas as pd; os.makedirs(D,exist_ok=True)
    if not os.path.exists(D+'meta.npz'): build(8.); build(2.)
    lib()
