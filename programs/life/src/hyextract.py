"""Proposal A: own light curves from the public rateints of MIRI LRS slitless, read by range requests (only the images). Bad pixels repaired, cosmic rays replaced by a running median. Kept per integration and detector row: raw sums over 7 and 9 columns, optimal sum over 9 columns (median profile), and two backgrounds as in the published reductions of K2-18 b (JExoRES: columns 11-30 and 44-63; JexoPipe: 10-14 and 60-66).
Usage: hyextract.py <prefix, e.g. jw02722002001_04103> ... Each segment is saved, so a restart resumes. Output data/life/jw/lc/<prefix>.npz: t (BJD TDB), w, L[kind,time,row] with kind = raw7, raw9, opt9, bgA, bgB; ow (sum of the optimal weights), pos, ng"""
import sys,os,numpy as np; sys.path.insert(0,"programs/life/src"); import safe,remote
from scipy.ndimage import median_filter
O="data/life/jw/lc/"; os.makedirs(O+"seg",exist_ok=True); R0,R1=95,400  # rows of 4.5 to 12.9 microns
OFF=7  # first detector row of the pipeline's wavelength table, found by matching the noise of 9 rows of K2-18 b (r = 0.65 to 0.87 at 7, below 0.16 at every other row)
def repair(S):
    m=np.nanmedian(S,0); z=~np.isfinite(m)
    for y,x in np.argwhere(z): q=[m[y+d,x] for d in(-2,-1,1,2) if 0<=y+d<m.shape[0] and np.isfinite(m[y+d,x])]; m[y,x]=np.mean(q) if q else 0
    r=S-m; r[~np.isfinite(r)]=0; f=median_filter(r,(21,1,1),mode="nearest"); e=r-f; s=1.4826*np.median(abs(e),0)+1e-9; b=(abs(e)>5*s)|~np.isfinite(S); r[b]=f[b]; return r+m,b,z
def segment(key,size):
    h,f=remote.fits(key,size); H=h[0].header; S=h["SCI"].data[:,R0:R1].astype(np.float32); it=h["INT_TIMES"].data; t=np.array(it["int_mid_BJD_TDB"],float); a=H.get("INTSTART",1)
    if len(t)!=len(S): t=t[a-1:a-1+len(S)]
    R,b,z=repair(S); A=np.median(R[:,:,np.r_[11:31,44:64]],2); B=np.median(R[:,:,np.r_[10:15,60:67]],2); m=np.median(R-A[:,:,None],0); P=np.clip(m[250-R0:380-R0,30:43],0,None).sum(0); c=36+int(round((P*np.arange(-6,7)).sum()/P.sum()))
    p=np.clip(m[:,c-4:c+5],0,None); v=np.var(np.diff(R[:,:,c-4:c+5],axis=0),axis=0)/2; v=np.maximum(v,np.median(v,1)[:,None]*.2); w=p/v; w=w*(p.sum(1)/(w*p).sum(1))[:,None]; q=(R[:,250-R0:380-R0,c-5:c+6]-A[:,250-R0:380-R0,None]).sum(1); pos=(q*np.arange(-5,6)).sum(1)/q.sum(1)
    return dict(t=t,L=np.array([R[:,:,c-3:c+4].sum(2),R[:,:,c-4:c+5].sum(2),(R[:,:,c-4:c+5]*w).sum(2),A,B],np.float32),ow=w.sum(1),pos=pos,c=c,ng=H["NGROUPS"],bad=b[:,:,c-4:c+5].mean(0),dead=z[:,c-4:c+5].sum(1),date=H["DATE-OBS"],target=H["TARGNAME"])
def keys(p,end): return sorted(k for k in remote.ls("jwst/public/%s/%s/%s"%(p[:7],p[:13],p)) if k[0].endswith(end))
def wave(p):
    h,f=remote.fits(*keys(p,"x1dints.fits")[0]); w=np.array(h["EXTRACT1D"].data["WAVELENGTH"][0],float); W=np.full(416,np.nan); W[OFF:OFF+len(w)]=w; return W[R0:R1]
def main(p):
    if os.path.exists(O+p+".npz"): return print(p,"exists")
    D=[]
    for k,z in keys(p,"mirimage_rateints.fits"):
        fn=O+"seg/"+os.path.basename(k)[:-5]+".npz"
        if not os.path.exists(fn) or safe.bad(fn) or "ow" not in np.load(fn).files: safe.savez(fn,**segment(k,z)); print(os.path.basename(k),flush=True)
        D.append(dict(np.load(fn)))
    # segments share one set of optimal weights only roughly: scale of the weights is per segment, so the background goes with it
    n=[len(d["t"]) for d in D]; safe.savez(O+p+".npz",t=np.concatenate([d["t"] for d in D]),L=np.concatenate([d["L"] for d in D],1),w=wave(p),ow=np.array([d["ow"] for d in D]),n=n,pos=np.concatenate([d["pos"] for d in D]),c=[d["c"] for d in D],ng=D[0]["ng"],dead=D[0]["dead"],bad=np.mean([d["bad"] for d in D],0),target=D[0]["target"],date=D[0]["date"]); print(p,sum(n),"done",flush=True)
    for k,z in keys(p,"mirimage_rateints.fits"): os.remove(O+"seg/"+os.path.basename(k)[:-5]+".npz")
if __name__=="__main__":
    for p in sys.argv[1:]:
        try: main(p)
        except Exception as e: print(p,"Error",repr(e)[:300],flush=True)
