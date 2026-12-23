"""Moving stacks of the ZTF images at the predicted places of a linked object (no fit), and the same stack at 200 places that move along with it (null)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,os; from astropy.io import fits; from scipy.ndimage import shift; D='data/solarsystem/unk/'
def stack(n,filt=None):
    f=D+f'ztf_{n}.csv'
    if not os.path.exists(f) or os.path.getsize(f)<50: print(n,'no images'); return None
    t=pd.read_csv(f); t=t[t.filt.isin(filt)] if filt else t; H=25; C=[];W=[];zp=[]
    for r in t.itertuples():
        h=fits.open(D+'ztf/'+r.file)[0]; im=h.data.astype(float); bg=np.nanmedian(im); im=im-bg; sd=1.4826*np.nanmedian(np.abs(im)); s=10**(-.4*(h.header['MAGZP']-25)); y,x=int(round(r.Y)),int(round(r.X)); 
        if min(y,x)<H+1 or y+H+2>im.shape[0] or x+H+2>im.shape[1]: continue
        c=im[y-H-1:y+H+2,x-H-1:x+H+2]; c=np.nan_to_num(shift(np.nan_to_num(c),(y-r.Y,x-r.X),order=1))[1:-1,1:-1]; C.append(np.clip(c,-5*sd,25*sd)*s); W.append(1/(sd*s)**2)
    C,W=np.array(C),np.array(W); lo=np.array([np.where(c>3.5/np.sqrt(w),np.nan,c) for c,w in zip(C,W)]); w=W[:,None,None]*np.isfinite(lo); S=np.nansum(lo*w,0)/np.maximum(w.sum(0),1e-30); yy,xx=np.mgrid[-H:H+1,-H:H+1]; ap=lambda a,b:np.nansum(np.where((xx-a)**2+(yy-b)**2<=2.6**2,S,0)); rg=np.random.default_rng(2); P=[]
    while len(P)<200:
        a,b=rg.uniform(-21,21,2)
        if a*a+b*b>49: P.append(ap(a,b))
    P=np.array(P); m=np.median(P); e=1.4826*np.median(np.abs(P-m)); F=ap(0,0)-m; k=t.G.median(); g=[(ap(a,b),a,b) for a in np.arange(-3,3.1,.5) for b in np.arange(-3,3.1,.5)]; pk=max(g); print(n,'images',len(C),'stack signal %.1f sigma; null of 200 places: max %.1f, above 4 sigma %d; magnitude %.2f expected G %.2f; peak at %.1f, %.1f pixels (1 arcsec each)'%(F/e,((P-m)/e).max(),((P-m)/e>4).sum(),25-2.5*np.log10(max(F,1e-9)),k,pk[1],pk[2]),'| single images with positive signal %d of %d'%((t.snr>0).sum(),len(t))); return S
if __name__=='__main__':
    R={n:stack(n) for n in sys.argv[1:]}; np.savez(D+'stacks.npz',**{k:v for k,v in R.items() if v is not None})
