import sys; sys.path.insert(0,".")
from gdr4.tap import tap_async
import numpy as np,requests,io,zipfile,os
from astropy.io import fits
def get(ids):
    os.makedirs("ctl",exist_ok=True); todo=[i for i in ids if not os.path.exists(f"ctl/{i}.fits")]
    for k in range(0,len(todo),25):
        r=requests.post("https://gea.esac.esa.int/data-server/data",data=dict(ID=",".join(map(str,todo[k:k+25])),RETRIEVAL_TYPE="RESIDUAL_IMAGE",DATA_STRUCTURE="DATAMODEL_STANDARD",FORMAT="fits",RELEASE="Gaia DR4",USE_ZIP_ALWAYS="true"),timeout=600)
        try: z=zipfile.ZipFile(io.BytesIO(r.content))
        except Exception: print("fail",r.content[:200]); continue
        for n in z.namelist():
            i=n.split("_")[-1].split(".")[0]; open(f"ctl/{i}.fits","wb").write(z.read(n))
def peak(p,rmin=90,rmax=1200):
    h=fits.open(p); f=h[1].data.astype(float); e=h[2].data.astype(float); ny,nx=f.shape; px=h[1].header["CDELT1"]*3.6e6
    y,x=np.mgrid[:ny,:nx]; dx=(x+1-h[1].header["CRPIX1"])*px; dy=(y+1-h[1].header["CRPIX2"])*px; r=np.hypot(dx,dy)
    k=(r>rmin)&(r<rmax)&np.isfinite(f)&(e>0); g=np.where(k,f,-np.inf); i=np.argmax(g); X,Y=dx.flat[i],dy.flat[i]
    q=(np.hypot(dx-X,dy-Y)<75)&np.isfinite(f); w=np.clip(f[q],0,None); X,Y=(w*dx[q]).sum()/w.sum(),(w*dy[q]).sum()/w.sum()
    a=(np.hypot(dx-X,dy-Y)<240)&(r>60)&np.isfinite(f)
    an=(abs(r-np.hypot(X,Y))<60)&(np.hypot(dx-X,dy-Y)>300)&np.isfinite(f)
    return np.hypot(X,Y),np.degrees(np.arctan2(X,Y))%360,f.flat[i],f.flat[i]/e.flat[i],f[a].sum(),np.nanstd(f[an]) if an.any() else np.nan,px
if __name__=="__main__":
    print("HD7977 sep %.0f PA %.1f peak %.0f snr %.0f sum %.0f annulus_sd %.1f px %.0f"%peak("img/RESIDUAL_IMAGE_Gaia_DR4_510911618569239040.fits"))
    q=tap_async("select top 60 g.source_id,g.phot_g_mean_mag as gm,g.phot_g_mean_flux as fl,g.ruwe,g.ipd_gof_harmonic_amplitude as amp from gaiadr4.gaia_source g where g.phot_g_mean_mag between 8.7 and 9.1 and g.bp_rp between 0.6 and 0.95 and g.ruwe<1.15 and g.random_index<400000000")
    get(q.source_id.tolist()); R=[]
    for r in q.itertuples():
        p=f"ctl/{r.source_id}.fits"
        if os.path.exists(p): R.append((*peak(p)[:6],r.gm,r.amp))
    R=np.array(R); print("controls with image",len(R),"of",len(q)); print("peak pct 50/90/100",np.percentile(R[:,2],[50,90,100]).round(0),"snr pct",np.percentile(R[:,3],[50,90,100]).round(0),"sum pct",np.percentile(R[:,4],[50,90,100]).round(0))
    print("controls whose peak exceeds HD7977's 951:",(R[:,2]>951).sum()); print(R[np.argsort(-R[:,2])][:6].round(1))
