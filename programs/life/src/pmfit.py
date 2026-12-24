"""Proposal B, step 3. For each spectrum: predict the region of each line from the most similar other stars, measure what is left at the line, add up over the lines of an element. Null: the whole line list moved by the same velocity.
Usage: pmfit.py <dev|held|all> <elements,comma> [max spectra]. dev = even star number."""
import sys,glob,os,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from pmget import W,LG,DV,D,C; from pmlines import ALL,strength
K=60; HALF=2.6; CORE=.10; SIG=.045
SH=np.r_[0,[s*v for v in np.linspace(24,150,20) for s in(1,-1)]]                                 # km/s
def load():
    F=sorted(glob.glob(D+"sp/*.npz")); M=[]; Y=np.lib.format.open_memmap(D+"Y.npy","w+",np.float16,(len(F),len(W)))
    for i,f in enumerate(F):
        z=np.load(f); Y[i]=z["y"]; M.append((os.path.basename(f)[:-4],str(z["name"]),int(z["star"]),float(z["snr"]),float(z["v"]),float(z["q"]),bool(z["sun"])))
    Y.flush(); m=pd.DataFrame(M,columns=["id","name","star","snr","v","q","sun"]); m.to_parquet(D+"Y.parquet"); return m
def features(m):
    Y=np.load(D+"Y.npy",mmap_mode="r"); ok=((W>4150)&(W<4290))|((W>4400)&(W<4700))|((W>5000)&(W<5280)); 
    for L in ALL.values():
        for l,_,_ in L: ok&=np.abs(W-l)>.35
    i=np.where(ok)[0]; i=i[:len(i)//10*10]; return np.array([Y[j][i].astype(np.float32).reshape(-1,10).mean(1) for j in range(len(m))])
def width(m):
    """sharpness: share of the variance of the spectrum on scales below 12 km/s"""
    Y=np.load(D+"Y.npy",mmap_mode="r"); a,b=np.searchsorted(W,[5080,5270]); o=[]
    for j in range(len(m)): y=Y[j,a:b].astype(np.float32); c=np.cumsum(np.r_[0,y]); s=(c[15:]-c[:-15])/15; o.append(np.std(y[7:-7]-s)/max(np.std(s),1e-3))
    return np.array(o)
def main(which,els,nmax=None):
    m=load() if not os.path.exists(D+"Y.parquet") or "--load" in sys.argv else pd.read_parquet(D+"Y.parquet"); F=features(m); F=np.clip(F,0,1.2); m["sharp"]=width(m); good=(m.q>.35)&np.isfinite(F).all(1); Y=np.load(D+"Y.npy",mmap_mode="r"); n2=(F**2).sum(1); G=np.where(good)[0]
    use=G if which=="all" else G[(m.star.values[G]%2)==(0 if which=="dev" else 1)]; use=use[:nmax] if nmax else use; print(len(m),"spectra",len(use),"used",flush=True); R={e:np.full((len(m),len(SH),len(ALL[e])),np.nan,np.float32) for e in els}; near=np.full(len(m),np.nan)
    for c,j in enumerate(use):
        d=n2[G]+n2[j]-2*F[G]@F[j]; d[m.star.values[G]==m.star.values[j]]=np.inf; o=np.argsort(d)[:K]; near[j]=np.sqrt(d[o].mean()/F.shape[1]); P=G[np.sort(o)]
        for e in els:
            for a,(l0,_,_) in enumerate(ALL[e]):
                lo,hi=np.searchsorted(W,[l0*(1-155/C)-HALF,l0*(1+155/C)+HALF]); 
                if lo<=0 or hi>=len(W): continue
                yy=Y[j,lo:hi].astype(np.float64); X=Y[P,lo:hi].astype(np.float64); w=W[lo:hi]; X=np.vstack([X,np.ones(len(w))])
                if not (np.isfinite(yy).all() and yy.std()>1e-4): continue
                for b,v in enumerate(SH):
                    l=l0*(1+v/C); s=np.abs(w-l)<HALF; k=np.abs(w[s]-l)>CORE; A=X[:,s]; t=yy[s]; mu=A[:-1][:,k].mean(1); B=A.copy(); B[:-1]-=mu[:,None]; Q=B[:,k]@B[:,k].T; lam=1e-3*np.trace(Q[:-1,:-1])/K+1e-3; Q[range(K),range(K)]+=lam; f=t[k].mean(); co=np.linalg.solve(Q,B[:,k]@(t[k]-f)); r=(f+co@B)-t                # positive = more absorption than predicted
                    u=np.exp(-.5*((w[s]-l)/SIG)**2)*(~k); R[e][j,b,a]=(r*u).sum()/(u*u).sum()*SIG*np.sqrt(2*np.pi)*1000                     # equivalent width in milliangstrom
        if c%200==0: print(c,flush=True)
    m["near"]=near; m.to_parquet(D+f"m_{which}.parquet"); np.savez(D+f"R_{which}.npz",**R); print("DONE",flush=True)
if __name__=="__main__": main(sys.argv[1],sys.argv[2].split(","),int(sys.argv[3]) if len(sys.argv)>3 and sys.argv[3].isdigit() else None)
