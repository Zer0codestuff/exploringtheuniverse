"""Edenhofer et al. 2024 dust map (Zenodo 10658339): differential extinction per parsec, HEALPix nside 256, 516 shells, 69 to 1250 pc. Downloads the mean cube once (1.6 GB) and gives densities."""
import requests,os,io,numpy as np
from astropy.io import fits
U="https://zenodo.org/api/records/10658339/files/mean_and_std_healpix.fits/content"; F="data/life/eden_mean.npy"
def rng(a,b):
    for t in range(6):
        try:
            r=requests.get(U,headers={"Range":f"bytes={a}-{b-1}"},timeout=600)
            if r.status_code==206: return r.content
        except Exception as e: print(e,flush=True)
    raise SystemExit("zenodo")
if __name__=="__main__":
    h=rng(0,5760); H=fits.Header.fromstring(h[2880*0:].decode("latin1")) ; print({k:v for k,v in H.items() if "NAX" in k or "BIT" in k or k in("SIMPLE","ORDER","NSIDE")})
    ns=[int(x) for x in h.decode("latin1").split("NAXIS2  =")[1][:21].split()[:1]] if "NAXIS2  =" in h.decode("latin1") else [516]; n=ns[0]; print("shells",n); P=786432; m=np.lib.format.open_memmap(F,"w+",np.float32,(n,P)); s=16
    for i in range(0,n,s): j=min(i+s,n); m[i:j]=np.frombuffer(rng(5760+i*P*4,5760+j*P*4),">f4").reshape(j-i,P); print(i,flush=True)
    m.flush(); a=5760+n*P*4; a=(a+2879)//2880*2880; std=n*P*4; print("next header",rng(a,a+2880)[:400]); print("DONE")
