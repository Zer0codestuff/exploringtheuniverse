"""Stellar template basis: clipped PCA of the clean high S/N spectra of the development files."""
import numpy as np, rvsio as R
z=np.load(R.D+"dev/train.npz"); F=z["f"].astype(np.float32); sn=z["sn"]
nb=R.NB; x=(np.arange(nb)+.5)/nb
C,_=np.linalg.qr(np.stack([np.cos(np.pi*k*x) for k in range(12)]).T); C=C.astype(np.float32)
good=np.isfinite(F).mean(1)>.9; F=F[good]; sn=sn[good]
F/=np.nanmedian(F,1,keepdims=True); bad=~np.isfinite(F); F[bad]=1.
F[np.abs(F)>5]=1.
print(F.shape, np.percentile(sn,[5,50,95]),flush=True)
mu=F.mean(0); keep=np.ones(len(F),bool); X=F.copy()
npc=60
for it in range(6):
    Y=X-(X@C)@C.T
    w=np.minimum(sn,150)[:,None]/150
    G=(Y[keep]*w[keep]).T@(Y[keep]*w[keep]); ev,V=np.linalg.eigh(G.astype(float)); V=V[:,::-1][:,:npc].T.astype(np.float32); ev=ev[::-1]
    Q=np.linalg.qr(np.concatenate([C,V.T],1))[0]
    M=(X@Q)@Q.T; r=F-M; sc=1.4826*np.median(np.abs(r),1)[:,None]
    clip=np.abs(r)>5*sc; X=np.where(clip|bad,M,F)
    chi=(np.abs(r)*(~bad)).mean(1)*sn; keep=chi<np.quantile(chi,.997)
    print(it,clip.mean(),np.percentile(chi,[50,90,99,99.9]),flush=True)
print("ev frac",np.round(1-np.cumsum(ev[:60])/ev.sum(),5)[[5,10,20,30,40,59]])
np.savez(R.D+"dev/basis.npz",V=V,mu=mu,ev=ev)
# training-set residual scatter in units of photon noise against number of components
for k in (10,20,30,40,60):
    Q=np.linalg.qr(np.concatenate([C,V[:k].T],1))[0]; r=X-(X@Q)@Q.T
    for lo,hi in((25,50),(50,100),(100,200),(200,1e5)):
        m=(sn>lo)&(sn<=hi); s=1.4826*np.median(np.abs(r[m]),1)*sn[m]; print(k,lo,m.sum(),np.round(np.percentile(s,[10,50,90]),2),end=" | ")
    print()
