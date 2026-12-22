import numpy as np,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
h=fits.open("img/RESIDUAL_IMAGE_Gaia_DR4_510911618569239040.fits"); f,e,n,m=[h[i].data.astype(float) for i in range(1,5)]
print("flux min/max",np.nanmin(f),np.nanmax(f),"nobs",n.min(),n.max(),"mask",np.unique(m)); s=f/e; print("snr",np.nanmin(s),np.nanmax(s))
fig,a=plt.subplots(1,3,figsize=(16,5)); ex=[-1.53,1.53,-1.53,1.53]
for x,d,t in zip(a,(np.arcsinh(f/np.nanmedian(e)),s,n),("asinh flux/err","snr","nobs")): im=x.imshow(d,origin="lower",extent=ex,cmap="magma"); x.set_title(t+" (x: +RA right)"); plt.colorbar(im,ax=x)
# expected direction of companion: along acceleration PA 242-253 -> dE,dN
for pa in (242,253): a[0].plot([0,1.2*np.sin(np.radians(pa))],[0,1.2*np.cos(np.radians(pa))],"c--",lw=.8)
plt.savefig("hd_res.png",dpi=80)
y,x=np.mgrid[:102,:102]; dx=(x+1-51.5)*30; dy=(y+1-51.5)*30; r=np.hypot(dx,dy); pa=np.degrees(np.arctan2(dx,dy))%360
for r0 in range(30,900,60):
    k=(r>=r0)&(r<r0+60)&np.isfinite(f); i=np.argmax(np.where(k,f,-1e99)); print(r0,"median %.0f max %.0f at PA %.0f r %.0f | mean flux PA 230-260: %.0f opp 50-80: %.0f"%(np.median(f[k]),f.flat[i],pa.flat[i],r.flat[i],np.nanmean(f[k&(pa>230)&(pa<260)]) if (k&(pa>230)&(pa<260)).any() else np.nan,np.nanmean(f[k&(pa>50)&(pa<80)]) if (k&(pa>50)&(pa<80)).any() else np.nan))
