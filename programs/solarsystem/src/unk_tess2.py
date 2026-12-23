"""Pictures, light and positions of the body found in TESS along one orbit. unk_tess2.py FILE(orbit json: y, t0) DAY0 DAY1 [label] ; -best takes the best orbit of fine.npz nearest rho,k"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,glob,json,warnings; from astropy.wcs import WCS; from astropy.io import fits; from scipy.interpolate import CubicSpline as CS; import unk_link as L,response as Q; from scipy.ndimage import gaussian_filter,shift; warnings.filterwarnings('ignore'); D='data/solarsystem/unk/neo/'; JD=2455197.5; Cc=173.1446327; BRIGHT=80.; EXPO=30/1440.
def bary(h):
    'time at the spacecraft: the header times carry the barycentric correction of the field'
    import re; return float(re.search(r'BARYCORR=\s*([-+0-9.Ee]+)',str(h['hdr'])).group(1))
def tess(): z=np.load(D+'tesspos.npz') if __import__('os').path.exists(D+'tesspos.npz') else np.load(D+'fine.npz'); return CS(z['tt'],z['tp'])
def path(y,t0,tp,t):
    """direction seen from TESS at times t (TDB days since J2010): astrometric place, as the star catalogue"""
    o=tp(t); c,r=L.sky(np.asarray(y)[None],t0,t,o); u=c[:,0]; return np.degrees(np.arctan2(u[:,1],u[:,0]))%360,np.degrees(np.arcsin(u[:,2]))
_W=None
def when(f):
    global _W
    import os
    if _W is None: _W=json.load(open(D+'when.json')) if os.path.exists(D+'when.json') else {}
    k=f.split('/')[-1]
    if k not in _W:
        try: q=np.load(f); _W[k]=[(float(q['t0'])+float(q['t1']))/2+2457000-JD-bary(q),int(q['q'])]; json.dump(_W,open(D+'when.json','w')) if len(_W)%50==0 else None
        except Exception: return 1e9,1
    return _W[k]
def stamps(y,t0,d0,d1,h=9,off=(0.,0.)):
    """one difference stamp per image, centred on the predicted place (nearest pixel), with variance, subpixel offset and local WCS"""
    tp=tess(); z=np.load(D+'fine.npz'); tb=float(z['tb']); out=[]
    for c in (1,2,3,4):
        M=[]
        for f in sorted(glob.glob(D+f'tess/tess*-2-{c}-*.npz')):
            tm,ql=when(f)
            if d0<=tm-tb<d1 and ql==0: M.append((tm,f))
        if not M: continue
        M.sort(); t=np.array([m[0] for m in M]); a,d=path(y,t0,tp,t); a2,d2=path(y,t0,tp,t+.01); a=a+off[0]/np.cos(np.radians(d)); d=d+off[1]; wc=WCS(fits.Header.fromstring(str(np.load(M[len(M)//2][1])['hdr'])))
        try: x,yy=wc.all_world2pix(a,d,0,quiet=True)
        except Exception: continue
        x2,y2=wc.all_world2pix(a2+off[0]/np.cos(np.radians(d)),d2+off[1],0,quiet=True); vx,vy=(x2-44-(x-44))/.01*EXPO,(y2-yy)/.01*EXPO; x=x-44; ok=(x>h+2)&(x<2046-h)&(yy>h+2)&(yy<2046-h)
        if not ok.any(): continue
        for b in range(0,len(M),48):
            i=np.arange(b,min(b+48,len(M))); 
            if not ok[i].any(): continue
            if len(i)<16: i=np.arange(max(0,len(M)-48),len(M)); 
            x0,x1,y0,y1=int(np.nanmin(x[i][ok[i]]))-h-6,int(np.nanmax(x[i][ok[i]]))+h+7,int(np.nanmin(yy[i][ok[i]]))-h-6,int(np.nanmax(yy[i][ok[i]]))+h+7; x0,y0=max(x0,0),max(y0,0); C=np.stack([np.load(M[k][1])['d'][y0:y1,x0:x1] for k in i]); ref=np.median(C,0); C=C-ref; sg=1.4826*np.median(abs(C),0); gy,gx=np.gradient(ref); sg=np.sqrt(sg**2+.3**2+(.01*np.maximum(ref,0))**2+(.02*np.hypot(gx,gy))**2); sg[ref>BRIGHT]=1e3            # no weight on bright stars
            for n,k in enumerate(i):
                if not ok[k] or k<b: continue
                ix,iy=int(round(x[k])),int(round(yy[k])); s=np.s_[iy-y0-h:iy-y0+h+1,ix-x0-h:ix-x0+h+1]; im,v=C[n][s],sg[s]**2
                if im.shape!=(2*h+1,2*h+1): continue
                out.append(dict(t=t[k],ccd=c,im=np.clip(im,-8*v**.5,8*v**.5),v=v,fx=x[k]-ix,fy=yy[k]-iy,vx=vx[k],vy=vy[k],ra=a[k],dec=d[k],x=x[k],y=yy[k],wc=wc))
    return out
def psf(q,dx,dy,s=1.1):
    """template on the stamp: Gaussian drawn along the motion during the 30 minute exposure; dx, dy arrays -> (len, ny, nx)"""
    h=q['im'].shape[0]//2; g=np.arange(-h,h+1); L=np.hypot(q['vx'],q['vy']); m=max(3,int(np.ceil(L/.7))); u=(np.arange(m)+.5)/m-.5; dx,dy=np.atleast_1d(dx),np.atleast_1d(dy); X=np.exp(-(g[None,None]-q['fx']-dx[:,None,None]-(u*q['vx'])[None,:,None])**2/2/s**2); Y=np.exp(-(g[None,None]-q['fy']-dy[:,None,None]-(u*q['vy'])[None,:,None])**2/2/s**2); return np.einsum('kmy,kmx->kyx',Y,X)/m/(2*np.pi*s*s)
def fitpsf(S,s=1.1,r=2.5):
    """joint fit of flux and centre offset (pixels) to a list of stamps: grid of offsets, weighted by inverse variance"""
    g=np.arange(-r,r+.01,.1); gx,gy=[a.ravel() for a in np.meshgrid(g,g)]; B=np.zeros((2,len(gx)))
    for q in S: p=psf(q,gx,gy,s); B[0]+=np.einsum('kyx,yx->k',p,q['im']/q['v']); B[1]+=np.einsum('kyx,yx->k',p**2,1/q['v'])
    n=len(g); B=B.reshape(2,n,n); sn=B[0]/np.sqrt(B[1]); a,b=np.unravel_index(sn.argmax(),sn.shape); c=n//2; L=np.mean([np.hypot(q['vx'],q['vy']) for q in S]); return dict(sn=sn.max(),dx=g[b],dy=g[a],flux=B[0][a,b]/B[1][a,b],sn0=sn[c,c],flux0=B[0][c,c]/B[1][c,c],L=L,ang=np.arctan2(np.mean([q['vy'] for q in S]),np.mean([q['vx'] for q in S])),ea=1.3*np.sqrt(1+L**2/12/1.21)/sn.max(),ec=1.3/sn.max(),map=sn)
if __name__=='__main__':
    z=np.load(D+'fine.npz')
    if sys.argv[1]=='-best':
        rho,k=map(float,sys.argv[2].split(',')); j=np.argmin(((np.exp(z['lr'])-rho)/.001)**2+((z['rd']-k)/.2)**2); T=z['T']; X=z['X'][:,j]; f=CS(T,X); t0=float(z['tb']); y=np.r_[f(t0),f(t0,1)]; json.dump(dict(y=y.tolist(),t0=t0),open(D+'best0.json','w')); A=sys.argv[3:]
    else: q=json.load(open(sys.argv[1])); y,t0=np.array(q['y']),q['t0']; A=sys.argv[2:]
    S=stamps(y,t0,float(A[0]),float(A[1])); tb=float(z['tb']); print(len(S),'stamps; ccds',pd.Series([s['ccd'] for s in S]).value_counts().to_dict()); f=fitpsf(S); print('all: S/N %.1f offset px %.1f %.1f T %.2f; at the predicted place %.1f'%(f['sn'],f['dx'],f['dy'],20.44-2.5*np.log10(f['flux']),f['sn0'])); t=np.array([s['t'] for s in S])-tb
    step=float(A[2]) if len(A)>2 else .5
    for a in np.arange(float(A[0]),float(A[1]),step):
        i=np.where((t>=a)&(t<a+step))[0]
        if len(i)<8: continue
        g=fitpsf([S[k] for k in i]); print('day %.2f  n %d  S/N %.1f  offset px %.1f %.1f  T %.2f | at the predicted place %.1f, T %.2f | RA %.4f Dec %.4f ccd %d x %.0f y %.0f'%(t[i].mean(),len(i),g['sn'],g['dx'],g['dy'],20.44-2.5*np.log10(max(g['flux'],1e-3)),g['sn0'],20.44-2.5*np.log10(max(g['flux0'],1e-3)),S[i[len(i)//2]]['ra'],S[i[len(i)//2]]['dec'],S[i[0]]['ccd'],S[i[0]]['x'],S[i[0]]['y']))
