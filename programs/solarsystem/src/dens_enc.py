"""Density against size, step 1. Encounters 1995 to 2026 of every asteroid of the first pass with all bodies of D >= 40 km and with their fake twins
(the same trajectory 40 days early, number + 10,000,000, no mass). dens_enc.py k nw -> data/solarsystem/dens/eXX.npy
rows: target, body, dv (um/s at the reference mass), b (au), t, H, n transits, forecast information; best 60 targets per body and bin."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from joint import *
DD='data/solarsystem/dens/'; ROLL=5; TW=10**7
def bodies(): p=pd.read_parquet('data/solarsystem/cat/phys.parquet',columns=['number','D']); return set(p[p.D>=40].number.astype(int))
def main(k,nw):
    os.makedirs(DD,exist_ok=True); T=LTab(8.); L=LLib(T); update_gm(T,T,L); B=bodies(); im=pd.read_pickle('data/solarsystem/infomodel.pkl').values; e=np.zeros((T.ast.shape[0],0,3)); g=np.zeros(0)
    mi=[i for i,n in enumerate(L.idm) if n in B]; li=[i for i,n in enumerate(L.num) if n in B and n not in set(L.idm)]; ids=np.r_[L.idm[mi],L.num[li]].astype(int); gm=np.r_[L.gmm[mi],L.gm[li]]; print('bodies',len(ids),'of',len(B),flush=True)
    P=np.concatenate([np.array(L.Pm[mi]),np.array(L.Pl[li])]); W=np.concatenate([np.array(L.Vm[mi]),np.array(L.Vl[li])]); P=np.ascontiguousarray(np.concatenate([P,np.roll(P,ROLL,1)])); W=np.ascontiguousarray(np.concatenate([W,np.roll(W,ROLL,1)])); ids=np.r_[ids,ids+TW]; gm=np.r_[gm,gm]
    n=T.n; d9=(np.zeros((n,3,9)),np.zeros((n,3,9)),np.zeros((n,K.S,3,9)))
    for b in range(20):
        out=f'{DD}e{b:02d}.npy'
        if b%nw!=k or os.path.exists(out): continue
        rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; r=rec[(rec[:,3]>=12)&(rec[:,1]>0)&(rec[:,4]>1.8)&(rec[:,4]<4.2)]; o=[]; t0=time.time()
        for q in r:
            k0=int(round((q[9]-T.t0)/T.h)); K2.integrate(q[10:13].copy(),q[13:16].copy(),k0,0,n,T.h,T.sun,T.vsun,T.pl,E.GMPL,e,g,-1,np.zeros(3),0,EX0,GX0,CM0,9,False,T.X0,T.V0,T.F,*d9)
            X=T.X0.copy();V=T.V0.copy(); X[:k0]=T.X0[:k0]-T.h*T.V0[:k0]+.5*T.h**2*T.F[:k0,4]; V[:k0]=T.V0[:k0]-T.h*T.F[:k0,4]
            if not np.isfinite(X).all(): continue
            s,bm,tm=np.zeros(len(gm)),np.zeros(len(gm)),np.zeros(len(gm)); strengths(X,V,P,W,gm,T.h,0,n,s,bm,tm); s*=U*1e6; tt=T.t0+tm
            j=np.flatnonzero((s>.3)&(ids%TW!=int(q[1]))&(tm>8*ROLL)); hb=int(np.clip(q[6]//1,8,18))-8; I=s[j]**2*10**im[hb,np.clip((tt[j]+5479)//(4*365.25),0,7).astype(int)]
            o.append(np.c_[np.full(len(j),q[1]),ids[j],s[j],bm[j],tt[j],np.full(len(j),q[6]),np.full(len(j),q[3]),I].astype('f4' if False else 'f8')[I>1e-6])
            if len(o)>=4000: o=[top(np.concatenate(o))]
        o=top(np.concatenate(o)); np.save(out+'.tmp.npy',o); os.rename(out+'.tmp.npy',out); print('enc',b,len(r),len(o),round(time.time()-t0),flush=True)
def top(a,m=60):
    a=a[np.lexsort((-a[:,7],a[:,1]))]; f=np.r_[0,np.flatnonzero(np.diff(a[:,1]))+1]; st=np.repeat(f,np.diff(np.r_[f,len(a)])); return a[np.arange(len(a))-st<m]
if __name__=='__main__': main(int(sys.argv[1]),int(sys.argv[2]))
