"""Proposal B, positive control: technetium in red giants with a published verdict (Uttenthaler et al. 2019, table with Tc yes/no) from UVES spectra, same normalisation and same prediction from other stars as in pmfit.py."""
import sys,os,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); import pmget as G; from pmget import *; from pmlines import ALL,strength
def template():
    m=pd.read_parquet(D+"harps.parquet"); q=sorted(os.listdir(D+"sp")); Y=[]
    for f in q:
        z=np.load(D+"sp/"+f)
        if str(z["name"]) in("HR_2959","HR 2959","V4412_Sgr","HD-41047","HR_2766","V716_CrA"): Y.append(z["y"].astype(float)-0); print(z["name"],z["v"],z["q"])
    return Y
def vel(y,ok,T):
    m=ok&(W>4150)&(W<4500); a=np.where(m,1-T,0); a[m]-=a[m].mean(); z=np.where(m,1-y,0); z[m]-=z[m].mean(); n=2**18; c=np.fft.irfft(np.fft.rfft(z,n)*np.conj(np.fft.rfft(a,n)),n); k=np.r_[np.arange(0,450),np.arange(-450,0)]; j=int(np.argmax(c[k])); return k[j]*DV,c[k][j]/np.sqrt((z**2).sum()*(a**2).sum())
if __name__=="__main__":
    o=pd.read_csv(D+"tc_spectra.csv"); o=o[(o.instrument_name=="UVES")&(o.snr>25)].sort_values("snr",ascending=False); o=pd.concat([o[o.groupby("star").cumcount()==0]]); print(len(o),o.Tc.value_counts().to_dict(),flush=True); T=None; R=[]; Y=[]
    ref=template(); T=np.clip(ref[0],0,1.3); 
    for r in o.itertuples():
        x=read(r.dp_id)
        if x is None: print("none",r.star); continue
        w,f=x; f=np.nan_to_num(f); w=w if np.median(w)>2000 else w*10; k=(w>3850)&(w<4530); w,f=w[k],f[k]
        if len(w)<5000: print("short",r.star,len(w)); continue
        st=np.median(np.diff(w)); g=np.arange(w[0],w[-1],.01); f=np.interp(g,w,f); y,c=norm(g,f); y0=np.interp(W,g,y); v,q=vel(y0,(W>g[0]+5)&(W<g[-1]-5),T); y1=np.interp(W,g/(1+v/C),y); Y.append(np.clip(y1,-.2,1.6)); R.append(dict(star=r.star,Tc=r.Tc,spt=r.spt,snr=r.snr,R=r.em_res_power,v=v,q=q)); print(r.star,r.Tc,round(v,1),round(q,2),flush=True)
    np.save(D+"uves_Y.npy",np.array(Y,np.float32)); pd.DataFrame(R).to_csv(D+"uves.csv",index=False); print("DONE")
