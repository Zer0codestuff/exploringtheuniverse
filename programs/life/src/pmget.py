"""Proposal B, step 2: download the best HARPS spectra of each star, keep 3850 to 5650 angstrom on one logarithmic grid (rest frame of the star), normalised by a running upper envelope. Raw files are never written to disk.
Per star the two best spectra of different nights; plus 400 spectra of sunlight (Sun, Moon, asteroids) as natural null stars."""
import requests,io,sys,os,threading,queue,time,numpy as np,pandas as pd
from astropy.io import fits; from scipy.ndimage import percentile_filter,gaussian_filter1d,median_filter
D="data/life/pm/"; DV=.8; LG=np.arange(np.log(3850),np.log(5650),DV/299792.458); W=np.exp(LG); C=299792.458
def norm(w,f):
    """continuum: 90% level in 3 angstrom steps, smoothed over about 12 angstrom"""
    b=np.arange(w[0],w[-1],3.); i=np.searchsorted(w,b); c=np.array([np.percentile(f[i[k]:i[k]+300],92) if i[k]+50<len(f) else np.nan for k in range(len(b))]); ok=np.isfinite(c)&(c>0)
    c=np.interp(b,b[ok],c[ok]); c=median_filter(c,9,mode="nearest"); c=gaussian_filter1d(c,2.5,mode="nearest"); return f/np.interp(w,b+1.5,c),np.interp(w,b+1.5,c)
def shift(w,y,tw,ty):
    """velocity against a template, by cross-correlation over 4400 to 4800 and 5200 to 5450 angstrom, +-500 km/s"""
    m=((tw>4400)&(tw<4800))|((tw>5200)&(tw<5450)); a=np.where(m,1-ty,0); a[m]-=a[m].mean(); z=np.interp(LG,np.log(w),1-y); z=np.where((W>4390)&(W<5460),z-z[m].mean(),0)
    n=2**18; c=np.fft.irfft(np.fft.rfft(z,n)*np.conj(np.fft.rfft(a,n)),n); k=np.r_[np.arange(0,625),np.arange(-625,0)]; q=c[k]; j=int(np.argmax(q)); s=k[j]; u=[c[s-1],c[s],c[s+1]]; o=.5*(u[0]-u[2])/(u[0]-2*u[1]+u[2]); return (s+o)*DV,q[j]/np.sqrt((z**2).sum()*(a**2).sum())
def read(i):
    for t in range(4):
        try:
            r=requests.get("https://dataportal.eso.org/dataPortal/file/"+i,timeout=120)
            if r.ok: d=fits.open(io.BytesIO(r.content))[1].data; w,f=d["WAVE"][0].astype(float),d["FLUX"][0].astype(float); return w,f
            if r.status_code in(401,403,404): return None
        except Exception: pass
        time.sleep(5)
def reduce(w,f,tpl):
    m=(w>3800)&(w<5720); w,f=w[m],np.nan_to_num(f[m]); y,c=norm(w,f); v,q=shift(w,y,W,tpl) if tpl is not None else (0,1); w2=w/(1+v/C); y2=np.interp(W,w2,y); fl=np.interp(W,w2,c); return np.clip(y2,-.2,1.6).astype(np.float16),v,q,fl[::400].astype(np.float32)
if __name__=="__main__":
    d=pd.read_parquet(D+"harps.parquet").sort_values("snr",ascending=False); n=d.target_name.astype(str); nm=d.groupby("star").target_name.agg(lambda v:" ".join(set(map(str,v)))); sun=nm.str.contains(r"(?i)sun|moon|vesta|ceres|solar|ganym|europa|callisto|jupiter|pallas|iris|juno|helios|sky|tycho|asteroid|comet"); d["sun"]=d.star.map(sun); d["night"]=np.floor(d.t_min-.7)
    s=d[~d.sun].drop_duplicates(["star","night"]); s=s[s.groupby("star").cumcount()<2]; top=s.groupby("star").snr.max(); s=s[s.star.map(top)>100]; u=d[d.sun&(d.snr>120)].sample(400,random_state=1); L=pd.concat([s,u]).sort_values("snr",ascending=False); L=pd.concat([L[L.groupby("star").cumcount()==0],L[L.groupby("star").cumcount()>0]]); print(len(L),"spectra",s.star.nunique(),"stars",flush=True)
    if not os.path.exists(D+"tpl.npy"):
        q=[read(i) for i in u[u.target_name.isin(["SUN","Sun","Moon"])].dp_id[:6]]; y0=reduce(*q[0],None)[0].astype(float); y0=reduce(*q[0],y0)[0].astype(float); np.save(D+"tpl.npy",np.median([reduce(*x,y0)[0] for x in q],0))
    tpl=np.load(D+"tpl.npy").astype(float); os.makedirs(D+"sp",exist_ok=True); have={f[:-4] for f in os.listdir(D+"sp")}; Q=queue.Queue(); [Q.put(r) for r in L.itertuples() if r.dp_id.replace(":","_") not in have]; print("to do",Q.qsize(),flush=True); t0=time.time(); k=[0]
    def work():
        while True:
            try: r=Q.get_nowait()
            except queue.Empty: return
            x=read(r.dp_id); k[0]+=1
            if x is not None:
                try: y,v,q,fl=reduce(*x,tpl); np.savez(D+"sp/"+r.dp_id.replace(":","_")+".npz",y=y,v=v,q=q,fl=fl,star=r.star,snr=r.snr,name=str(r.target_name),sun=r.sun)
                except Exception as e: print(r.dp_id,repr(e)[:80],flush=True)
            if k[0]%50==0: print(time.strftime("%H:%M"),k[0],Q.qsize(),f"{(time.time()-t0)/k[0]:.2f} s each",flush=True)
    T=[threading.Thread(target=work) for _ in range(4)]; [t.start() for t in T]; [t.join() for t in T]; print("DONE",flush=True)
