"""Proposal A (planets that do not exist): light curves from the public x1dints of MIRI LRS slitless, transit depth per channel by linear least squares. Control: K2-18 b against the published spectra."""
import sys,os,numpy as np; sys.path.insert(0,"programs/life/src")
D="data/life/jw/x1d/"
def load(name):
    f=D+name+".npz"
    if not os.path.exists(f):
        from astropy.io import fits; T=[];F=[];E=[]
        with fits.open(D+name+"_x1dints.fits",memmap=True) as h:
            for x in h:
                if x.name!="EXTRACT1D": continue
                d=x.data; T.append(np.array(d["TDB-MID"],float)); F.append(np.array(d["FLUX"],np.float32)); E.append(np.array(d["FLUX_ERROR"],np.float32)); w=np.array(d["WAVELENGTH"][0],float)
            hd=dict(h[0].header)
        np.savez(f,t=np.concatenate(T),F=np.concatenate(F),E=np.concatenate(E),w=w,ng=hd["NGROUPS"],date=hd["DATE-OBS"])
    z=np.load(f); o=np.argsort(z["t"]); return z["t"][o],z["w"],z["F"][o],z["E"][o]
def clean(F,k=5):
    "outliers in time, pixel by pixel, against a running median of 21 integrations"
    from scipy.ndimage import median_filter
    m=median_filter(F,(21,1),mode="nearest"); r=F-m; s=1.4826*np.nanmedian(abs(r),0); b=(abs(r)>k*s)|~np.isfinite(F); F=F.copy(); F[b]=m[b]; return F,b.mean()
def shape(t,t0,P,ar,inc,k,u=(.05,.12)):
    "transit of depth 1 (k^2) with quadratic limb darkening, small planet approximation refined on a disc grid"
    x=ar*np.sin(2*np.pi*(t-t0)/P); y=ar*np.cos(np.radians(inc))*np.cos(2*np.pi*(t-t0)/P); r,a=np.meshgrid((np.arange(12)+.5)/12,2*np.pi*(np.arange(24)+.5)/24); X=(r*np.cos(a)).ravel()*k; Y=(r*np.sin(a)).ravel()*k; W=r.ravel()/r.sum()
    d2=(x[:,None]+X)**2+(y[:,None]+Y)**2; mu=np.sqrt(np.clip(1-d2,0,None)); I=np.where(d2<1,1-u[0]*(1-mu)-u[1]*(1-mu)**2,0)/(1-u[0]/3-u[1]/6); return I@W
def white(t,W,sh,mid,width=.04):
    "mid time and time scale of the settling from the white light curve: grid, then finer grid"
    b=(1e99,)
    for T0s,taus in((mid+np.linspace(-width,width,17),np.geomspace(.004,.2,12)),(None,None),(None,None)):
        if T0s is None: st=(b[3],b[4]); T0s=b[1]+np.linspace(-1,1,9)*st[0]; taus=b[2]*np.geomspace(1/st[1],st[1],7)
        dT,dq=T0s[1]-T0s[0],taus[1]/taus[0]; c=min(((fit(t,W[:,None],g,q)[2]**2).sum(),T0,q) for T0 in T0s for g in[sh(T0)] for q in taus); b=c+(dT,dq)
    return b[1],b[2]
def fit(t,Y,g,tau,nb=None):
    "Y[time,channel] normalised; columns: 1, t, exp(-t/tau), -g. Returns depth, error from the scatter, residuals"
    x=(t-t[0]); A=np.c_[np.ones_like(x),x-x.mean(),np.exp(-x/tau),-g]; C=np.linalg.pinv(A.T@A); p=C@(A.T@Y); r=Y-A@p; s2=(r**2).sum(0)/(len(t)-4); base=p[0]; return p[3]/base,np.sqrt(C[3,3]*s2)/base,r/base
def bins(w,F,a,b): return np.array([F[:,(w>=x)&(w<y)].sum(1) for x,y in zip(a,b)]).T
RED={"R1":(2,3),"R2":(0,4)}  # reduction: (kind of sum, background). R1 as JExoRES: optimal over 9 columns, wide background; R2: box over 7 columns, narrow outer background as JexoPipe
def own(p,red="R1"):
    "own extraction: t, wavelength, F[time,row] for one of the two frozen reductions"
    z=np.load("data/life/jw/lc/"+p+".npz"); k,g=red if isinstance(red,tuple) else RED[red]; L=z["L"]; nb=np.repeat(z["ow"],z["n"],0) if k==2 else {0:7,1:9}[k]; F=L[k].astype(float)-nb*L[g]; o=np.argsort(z["t"]); w=z["w"]; ok=np.isfinite(w)&(np.median(F,0)>0); return z["t"][o],w[ok],F[o][:,ok]
def control(t,w,F,cut=250,say=""):
    import hydata as Dt; S=Dt.load(); a,b,y,e=S[[q for q in S if q[0]=="K2-18 b" and "JExoRES" in q[1]][0]]; y2,e2=S[[q for q in S if q[0]=="K2-18 b" and "JexoPipe" in q[1]][0]][2:]; F,bad=clean(F); W=F[:,(w>4.8)&(w<10)].sum(1); W/=np.median(W); u=1/e**2; m=lambda v:v-(v*u).sum()/u.sum(); c=lambda p,q:np.corrcoef(m(p),m(q))[0,1]
    T=t[cut:]; sh=lambda T0:shape(T,T0,32.94,79.9,89.55,.0535); T0,tau=white(T,W[cut:],sh,t[0]+.5*(t[-1]-t[0])); g=sh(T0); Y=bins(w,F[cut:],a,b); Y/=np.median(Y,0); d,s,r=fit(T,Y,g,tau); d*=1e6; s*=1e6
    print(say,"cut",cut,"mid %.3f h tau %.2f h | err mine/pub %.2f | corr JExoRES %.2f JexoPipe %.2f (each other %.2f) | rms diff/err %.2f %.2f (each other %.2f) | mean %.0f, pub %.0f"%((T0-t[0])*24,tau*24,np.median(s/e),c(d,y),c(d,y2),c(y,y2),np.std((m(d)-m(y))/e),np.std((m(d)-m(y2))/e2),np.std((m(y)-m(y2))/e),(d*u).sum()/u.sum(),(y*u).sum()/u.sum()),flush=True); return a,b,d,s,y,e,y2,e2
if __name__=="__main__":
    P="jw02722002001_04103"; Q={}
    for red in((2,3),(1,3),(0,3),(2,4),(1,4),(0,4)):
        for cut in(250,500): Q[red,cut]=control(*own(P,red),cut,str(red))
    r=Q[(2,3),250]; e=r[5]; u=1/e**2; m=lambda v:v-(v*u).sum()/u.sum()
    for k in Q: print(k,"against R1: corr %.2f rms/err %.2f"%(np.corrcoef(m(Q[k][2]),m(r[2]))[0,1],np.std((m(Q[k][2])-m(r[2]))/e)))
