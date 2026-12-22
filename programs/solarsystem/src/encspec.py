"""Encounters 1995 to 2026 of chosen bodies with every asteroid of the first pass (planets-only integration, enough for b to about 1e-4 au).
encspec.py bin0 bin1 ... -> data/solarsystem/spec/eXX.npy rows: target, special body, dv (um/s at the reference mass), b (au), t, H, n transits"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from joint import *
SPEC=[16,21,22,33,43,53,57,61,67,72,77,87,112,126,132,147,148,152,163,165,200,204,210,212,216,217,221,234,242,243,253,322,346,365,381,416,420,445,449,481,485,490,491,503,516,536,542,582,584,602,604,642,665,675,680,706,735,769,784,798,914,949,1015,1021,1171,1337,1686,3176,4003]
SD='data/solarsystem/spec/'; NEW=SPEC
if os.environ.get('SPECSET')=='2': NEW=[235,282,332,767,1428]; SPEC=SPEC+NEW; SD='data/solarsystem/spec2/'   # remaining impossible densities of the SiMDA catalogue
def main(bs):
    T=LTab(8.); L=LLib(T); ref=update_gm(T,T,L); e=np.zeros((T.ast.shape[0],0,3)); g=np.zeros(0); mi=[i for i,n in enumerate(L.idm) if n in NEW]; li=[i for i,n in enumerate(L.num) if n in NEW]
    P=np.concatenate([np.array(L.Pm[mi]),np.array(L.Pl[li])]); W=np.concatenate([np.array(L.Vm[mi]),np.array(L.Vl[li])]); P=np.ascontiguousarray(P);W=np.ascontiguousarray(W); gm=np.r_[L.gmm[mi],L.gm[li]]; ids=np.r_[L.idm[mi],L.num[li]]; print('bodies',dict(zip(ids.tolist(),(gm*E.AU**3/86400**2/E.K).round(5).tolist())),flush=True)
    n=T.n; d9=(np.zeros((n,3,9)),np.zeros((n,3,9)),np.zeros((n,K.S,3,9))); os.makedirs(SD,exist_ok=True)
    for b in bs:
        out=f'{SD}e{b:02d}.npy'
        if os.path.exists(out): continue
        rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; r=rec[(rec[:,3]>=12)&(rec[:,1]>0)&(rec[:,4]>1.8)&(rec[:,4]<4.2)]; o=[]; t0=time.time()
        for q in r:
            k0=int(round((q[9]-T.t0)/T.h)); K2.integrate(q[10:13].copy(),q[13:16].copy(),k0,0,n,T.h,T.sun,T.vsun,T.pl,E.GMPL,e,g,-1,np.zeros(3),0,EX0,GX0,CM0,9,False,T.X0,T.V0,T.F,*d9)
            X=T.X0.copy();V=T.V0.copy(); X[:k0]=T.X0[:k0]-T.h*T.V0[:k0]+.5*T.h**2*T.F[:k0,4]; V[:k0]=T.V0[:k0]-T.h*T.F[:k0,4]
            if not np.isfinite(X).all(): continue
            s,bm,tm=np.zeros(len(gm)),np.zeros(len(gm)),np.zeros(len(gm)); strengths(X,V,P,W,gm,T.h,0,n,s,bm,tm)
            for j in np.flatnonzero((s*U*1e6>.15)&(ids!=q[1])): o.append((q[1],ids[j],s[j]*U*1e6,bm[j],T.t0+tm[j],q[6],q[3]))
        np.save(out,np.array(o)); print('enc',b,len(r),len(o),round(time.time()-t0),flush=True)
if __name__=='__main__': main([int(a) for a in sys.argv[1:]])
