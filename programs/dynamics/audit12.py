"""Own checks: VLBA flux at B from the visibilities; Hubble two-point fit with a PSF taken from single quasars."""
import numpy as np,warnings;warnings.simplefilter('ignore')
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift,map_coordinates
from scipy.optimize import least_squares
C='nodes/gaia-dr4-quasar-pairs-hubble-check/cache/'
for b in'CX':
    f=fits.open(C+b+'_vis.fits');h=f[0].header;d=f[0].data;D=np.squeeze(d.data);print(b,D.shape,h['CRVAL4'] if h['CTYPE4']=='FREQ' else '',[ (h[f'CTYPE{k}'],h[f'NAXIS{k}'],h.get(f'CRVAL{k}'),h.get(f'CDELT{k}')) for k in range(2,h['NAXIS']+1)])
    pu=[n for n in d.parnames if n.startswith('UU')][0];pv=[n for n in d.parnames if n.startswith('VV')][0];u,v=d.par(pu),d.par(pv);fr=[h[f'CRVAL{k}'] for k in range(2,h['NAXIS']+1) if h[f'CTYPE{k}'].strip()=='FREQ'][0]
    IF=np.squeeze(np.array(f['AIPS FQ'].data['IF FREQ'])) if 'AIPS FQ' in f else np.array([0.]);IF=np.atleast_1d(IF);X=np.array(d.data,float);X=X.reshape(len(u),-1,X.shape[-2] if X.shape[-2]<5 else 1,X.shape[-1]) if False else np.squeeze(X)
    if X.ndim==3:X=X[:,:,None,:]
    ns=min(2,X.shape[2]);re=X[...,:ns,0];im=X[...,:ns,1];w=np.clip(X[...,:ns,2],0,None);nu=(fr+IF)[None,:]*np.ones((len(u),1));U=u[:,None]*nu;Vv=v[:,None]*nu;mas=np.pi/180/3.6e6
    z=(re+1j*im);W=w
    def at(e,n,Z=None):
        p=np.exp(-2j*np.pi*(U*e+Vv*n)*mas)[...,None];q=z if Z is None else Z;return ((q*p).real*W).sum()/W.sum()*1e3
    s=max([(at(e,n),e,n) for e in np.arange(-2,2.1,.25) for n in np.arange(-2,2.1,.25)]);print('  core',np.round(s,2))
    # self-model of the core: subtract baseline-smoothed amplitude (rows averaged over IF), then look at B and controls
    q=z*np.exp(-2j*np.pi*(U*s[1]+Vv*s[2])*mas)[...,None];r=np.hypot(U,Vv)/1e6;m=np.zeros_like(q);e=np.quantile(r,np.linspace(0,1,15));k=np.clip(np.digitize(r,e)-1,0,13)
    for j in range(14):o=k==j;m[o]=(q[o]*W[o]).sum()/W[o].sum()
    Z=(q-m)
    off=np.array([-213.8,-37.]) # B - A from Hubble 216.6 mas at 260.1 deg
    g=np.arange(-6,6.1,.75);best=max(at(off[0]+a,off[1]+c_,Z) for a in g for c_ in g)
    rng=np.random.default_rng(1);ctl=[]
    for _ in range(12):
        t=rng.uniform(0,2*np.pi);o=216.6*np.array([np.cos(t),np.sin(t)]);ctl.append(max(at(o[0]+a,o[1]+c_,Z) for a in g for c_ in g))
    print('  at B: max %.2f mJy, controls %.2f (%.2f to %.2f); lens would give %.1f'%(best,np.mean(ctl),min(ctl),max(ctl),.21*s[0]))
def cut(o,n=11):
    f=fits.open(C+f'if8a{o}q_flt.fits');I=f['SCI',1].data.astype(float);E=f['ERR',1].data;w=WCS(f['SCI',1].header,f);x,y=w.all_world2pix(f[0].header['RA_TARG'],f[0].header['DEC_TARG'],0) if 0<=w.all_world2pix(f[0].header['RA_TARG'],f[0].header['DEC_TARG'],0)[0]<I.shape[1] else (I.shape[1]/2,I.shape[0]/2)
    x,y=int(x),int(y);S=I[max(y-60,0):y+60,max(x-60,0):x+60].copy();q=np.array([[np.sort(S[a-1:a+2,b-1:b+2].ravel())[2:].sum() for b in range(1,S.shape[1]-1)] for a in range(1,S.shape[0]-1)]);j,i=np.unravel_index(q.argmax(),q.shape);y0,x0=max(y-60,0)+j+1,max(x-60,0)+i+1;bk=np.median(S);t=I[y0-n:y0+n+1,x0-n:x0+n+1]-bk;e=E[y0-n:y0+n+1,x0-n:x0+n+1];dq=f['DQ',1].data[y0-n:y0+n+1,x0-n:x0+n+1];J=w.pixel_scale_matrix if False else None
    a,b=w.all_pix2world([x0,x0+1,x0],[y0,y0,y0+1],0);cd=np.array([[(a[1]-a[0])*np.cos(np.radians(b[0])),(a[2]-a[0])*np.cos(np.radians(b[0]))],[b[1]-b[0],b[2]-b[0]]])*3.6e6;return t,e,(dq&~(64+32+2048))==0,cd,f[0].header['FILTER'],f[0].header['EXPTIME']
singles=['4uia','4uib','4uic','4uid','4uie','4uif','20d2','20d4','20d5','20d6','20d7','20d8']
P={}
for o in singles:
    t,e,g,cd,fl,_=cut(o);P.setdefault(fl,[]).append((t,e,g))
def sh(t,dx,dy):return shift(t,(dy,dx),order=3,mode='nearest')
def fit(o):
    t,e,g,cd,fl,_=cut(o);best=None
    for p,_,_ in P[fl]:
        p=p/p.sum()
        for th in np.arange(0,2*np.pi,np.pi/4):
          for r0 in(2.,5.):
            def m(x):return x[4]*sh(p,x[0],x[1])+x[5]*sh(p,x[0]+x[2],x[1]+x[3])
            er=np.hypot(e,.03*np.abs(t));F=t.sum();s=least_squares(lambda x:((m(x)-t)/er)[g],[0,0,r0*np.cos(th),r0*np.sin(th),.7*F,.25*F],max_nfev=60)
            if best is None or s.cost<best[0]:
                x=s.x.copy();
                if x[5]>x[4]:x[2:4]*=-1;x[4],x[5]=x[5],x[4]
                best=s.cost,x,least_squares(lambda y:((y[2]*sh(p,y[0],y[1])-t)/er)[g],[0,0,F]).cost
    v=cd@best[1][2:4];return fl,np.hypot(*v),np.degrees(np.arctan2(v[0],v[1]))%360,best[1][5]/best[1][4:6].sum(),2*best[2],2*best[0]
for n,L in(('J1600',['3lec','3led','3leg','3leh']),('J0111',['17rg','17rh','17rk','17rm'])):
    for o in L:
        try:print(n,o,*[x if isinstance(x,str) else round(float(x),3) for x in fit(o)],flush=True)
        except Exception as x:print(n,o,'failed',repr(x)[:150])
