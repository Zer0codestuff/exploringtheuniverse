"""Proposal B, step 4: statistic of each element for each spectrum (rules in LOG.md, 2026-12-24 11:33). Usage: pmana.py <dev|held|all> <elements>"""
import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from pmlines import ALL,strength; D="data/life/pm/"
mad=lambda x,ax=None:1.4826*np.nanmedian(np.abs(x-np.nanmedian(x,axis=ax,keepdims=True)),axis=ax)
def stat(R,e,T=5800.):
    """R: spectra x shifts x lines [mA]. Returns z at the lines, z at each shift, per line significance"""
    s=strength(ALL[e],T); s=s/s.max(); own=mad(R[:,1:],1); pop=mad(R[:,0],0); V=np.maximum(own,.1)**2+pop**2; w=s/V; w=np.where(np.isfinite(R[:,0])&np.isfinite(V),w,0); X=np.where(np.isfinite(R),R,0); T_=(X*w[:,None]).sum(2)/np.sqrt((w*w*V).sum(1))[:,None]; T_=T_-np.nanmedian(T_,0); W=mad(T_,0); amp=(X[:,0]*w).sum(1)/(w*s).sum(1); return T_/W,W,(X[:,0]-np.nanmedian(R[:,0],0))/np.sqrt(V),amp,1/np.sqrt((w*s).sum(1))
if __name__=="__main__":
    wh=sys.argv[1]; m=pd.read_parquet(D+f"m_{wh}.parquet"); q=np.load(D+f"R_{wh}.npz")
    for e in sys.argv[2].split(","):
        R=q[e]; k=np.isfinite(R[:,0]).sum(1)>=min(4,R.shape[2]//2); R=R[k]; z,W,li,amp,err=stat(R,e); o=m[k].copy(); o["z"],o["amp"],o["err"]=z[:,0],amp,err*W[0]; o["n2"]=(li>2).sum(1); o["neg"]=(li<-3).sum(1); print(f"== {e}: {len(o)} spectra; width of T {W[0]:.2f} (shifts {np.median(W[1:]):.2f}); error of the strongest line, median {np.median(o.err):.2f} mA; |z|>4,5,6 up {[(z[:,0]>c).sum() for c in(4,5,6)]} down {[(z[:,0]<-c).sum() for c in(4,5,6)]}; per shift up {[round((z[:,1:]>c).sum()/40,1) for c in(4,5,6)]} down {[round((z[:,1:]<-c).sum()/40,1) for c in(4,5,6)]}"); print(o.sort_values("z",ascending=False).head(25)[["name","snr","v","sharp","near","z","n2","neg","amp","err"]].round(2).to_string()); o.to_parquet(D+f"z_{wh}_{e}.parquet")
