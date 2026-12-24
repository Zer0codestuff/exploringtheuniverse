"""Blind search in TESS full frame images for the body of a short Gaia track. All orbits allowed by Gaia are drawn on difference images (TESScut) and stacked. unk_tesstrk.py ID SECTOR HALFWIDTH_DAYS
Statistic: highest S/N over all allowed orbits. Null: the same search with the path moved by 6 to 25 pixels in 60 directions, and with images of the same field at other times (path moved by days in time)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,os,io,zipfile,json,time,requests,glob,warnings,unk_orb as U,unk_fit as F,unk_link as L; from astropy.io import fits; from astropy.wcs import WCS; from scipy.interpolate import CubicSpline as CS; from scipy.ndimage import map_coordinates,convolve1d,median_filter; warnings.filterwarnings('ignore'); D='data/solarsystem/unk/'; TD=D+'tesstrk/'; os.makedirs(TD,exist_ok=True); JD=2455197.5; K=149597870.7
def tpos(t0,t1):
    f=TD+f'pos_{t0:.0f}_{t1:.0f}.npz'
    if not os.path.exists(f):
        r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND="'-95'",OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='VECTORS',CENTER="'500@0'",REF_PLANE='FRAME',OUT_UNITS="'AU-D'",START_TIME=f"'JD{JD+t0:.4f}'",STOP_TIME=f"'JD{JD+t1:.4f}'",STEP_SIZE="'1h'",VEC_TABLE='1',CSV_FORMAT='YES',TIME_TYPE='TDB'),timeout=300).text
        b=r[r.index('$$SOE')+5:r.index('$$EOE')].strip().split('\n'); a=np.array([[float(x.split(',')[j]) for j in (0,2,3,4)] for x in b]); np.savez(f,t=a[:,0]-JD,x=a[:,1:])
    z=np.load(f); return CS(z['t'],z['x'])
def cube(ra,de,sec,t0,t1,n=90):
    """difference cube of one tile: frames between t0 and t1 (TDB days since J2010 at the spacecraft)"""
    f=TD+f'sec_{sec}_{ra:.3f}_{de:.3f}_{n}.npz'
    if not os.path.exists(f):
        for k in range(4):
            r=requests.get('https://mast.stsci.edu/tesscut/api/v0.1/astrocut',params=dict(ra=f'{ra:.5f}',dec=f'{de:.5f}',y=n,x=n,units='px',sector=sec),timeout=900)
            if r.ok and r.content[:2]==b'PK': break
            print('tesscut',r.status_code,r.content[:100]); time.sleep(20)
        else: return None
        z=zipfile.ZipFile(io.BytesIO(r.content)); h=fits.open(io.BytesIO(z.read(z.namelist()[0]))); T=h[1].data; t=T['TIME']-T['TIMECORR']+2457000-JD; ok=np.isfinite(t); q=T['QUALITY'][ok]; fl=np.array(T['FLUX'][ok],dtype='f4'); hd=h[2].header; np.savez(f,t=t[ok],q=q,f=fl,hdr=hd.tostring(sep='\n')); h.close()
    z=np.load(f); ok=(z['t']>t0)&(z['t']<t1); return z['t'][ok],z['q'][ok],z['f'][ok].astype(float),WCS(fits.Header.fromstring(str(z['hdr']),sep='\n'))
def prepare(c,s=.95,bright=150.):
    t,q,f,w=c; good=(q==0)&np.isfinite(f).all((1,2)); t,f=t[good],f[good]
    if len(t)<20: return t[:0],f[:0],f[:0],w,np.zeros(f.shape[1:])
    ref=np.median(f,0); d=f-ref; m=ref<np.median(ref)+bright; d=d-np.array([np.median(x[m]) for x in d])[:,None,None]
    bl=np.stack([median_filter(x,15) for x in d]) if len(d)<700 else 0; d=d-bl; sd=1.4826*np.median(np.abs(d),0); fr=1.4826*np.median(np.abs(d)[:,m],1); ok=fr<2.*np.median(fr); d,t,fr=d[ok],t[ok],fr[ok]; gy,gx=np.gradient(ref); v=(sd**2+(.01*np.hypot(gx,gy))**2+.2**2); v=np.where(ref>np.median(ref)+bright*6,1e6,v)[None]*(fr/np.median(fr))[:,None,None]**2; d=np.clip(d,-6*np.sqrt(v),6*np.sqrt(v)); g=np.exp(-np.arange(-3,4)**2/2/s**2); g/=g.sum(); C=convolve1d(convolve1d(d/v,g,axis=1),g,axis=2); V=convolve1d(convolve1d(1/v,g*g,axis=1),g*g,axis=2); return t,C,V,w,ref
def stack(P,A,sh=(0.,0.),tt=None):
    """P: list of prepared tiles, A: function (tile index) -> x,y arrays (orbit, frame)"""
    a=0.;b=0.
    for i,p in enumerate(P):
        x,y=A[i]; n=p[1].shape; fr=np.broadcast_to(np.arange(n[0]),x.shape); X=x+sh[0]; Y=y+sh[1]; ok=(X>3)&(X<n[2]-4)&(Y>3)&(Y<n[1]-4)&p[5]; co=np.array([fr[ok],Y[ok],X[ok]]); u=np.zeros(x.shape); v=np.zeros(x.shape); u[ok]=map_coordinates(p[1],[co[0],co[1],co[2]],order=1); v[ok]=map_coordinates(p[2],[co[0],co[1],co[2]],order=1); a=a+u.sum(1); b=b+v.sum(1)
    return np.where(b>0,a/np.sqrt(np.maximum(b,1e-12)),0),np.where(b>0,a/np.maximum(b,1e-12),0),b
def orbits(sid,lim=9,step=.007,r=None):
    z=pd.read_parquet(D+f'class/{-sid}_0.4.parquet').rho.quantile([.005,.995]).values if r is None else r; lo,hi=z[0]/1.12,z[1]*1.12
    g=F.load([sid]); d,te,dof=U.fit(g,rho=np.exp(np.arange(np.log(lo),np.log(hi),step)),rd=np.linspace(-.022,.022,61),sal=U.salof(g),sac=.6); d=d[np.isfinite(d.chi2)]; b=d[(d.chi2-d.chi2.min()<lim)&(d.e<1.)&(d.q>.1)].copy(); return g,b,te
if __name__=='__main__':
    sid,sec,W=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); g,b,te=orbits(sid); tb=float(L.E.tcb2tdb(np.array([te]))[0]); Y=b[[f'y{k}' for k in range(6)]].values; tp=tpos(tb-15,tb+15); hel=lambda t:tp(t)-np.array([L.Q.planets(x)[0] for x in t])
    tg=np.arange(tb-W,tb+W+.01,.25); pr=U.pred(Y,tg,tb,hel(tg)); md=np.median(pr,0); md/=np.linalg.norm(md,axis=1)[:,None]; sp=np.degrees(np.sqrt(((pr-md)**2).sum(2)).max(0))*3600/21; print(sid,'orbits',len(Y),'G',g.g_mag.mean(),'spread in pixels at -W, 0, +W',sp[[0,len(tg)//2,-1]].round(1),'motion px',(np.linalg.norm(md[-1]-md[0])*206265/21).round(),flush=True)
    N=90; cs=[]; cur=None        # tiles along the path
    for k in range(len(tg)):
        if cur is None or np.linalg.norm(md[k]-md[cur])*206265/21>50: cs.append(k); cur=k
    P=[];A=[]; srt=np.argsort(b.rho.values)
    for j,k in enumerate(cs):                      # for every piece of time a row of tiles along the family of places
        k2=cs[j+1] if j+1<len(cs) else len(tg)-1; m=(k+k2)//2; li=pr[srt,m]; cen=[li[0]]
        far=lambda u:min(np.linalg.norm(u-c)*206265/21 for c in cen)
        while True:
            dd=np.array([far(u) for u in li]); 
            if dd.max()<34 or len(cen)>=6: break
            cen.append(li[np.flatnonzero(dd>=34)[0]] if len(cen)>1 or dd.max()<50 else li[np.abs(dd-45).argmin()])
        cen=[c/np.linalg.norm(c) for c in cen]; TL=[]
        for c_ in cen:
            ra,de=np.degrees(np.arctan2(c_[1],c_[0]))%360,np.degrees(np.arcsin(c_[2])); c=cube(ra,de,sec,tb-W-1.2,tb+W+1.2,N)
            if c is None or len(c[0])<20: continue
            t,C,V,w,ref=prepare(c); use=(t>=tg[k])&(t<tg[k2])
            if use.sum()<4: continue
            q=U.pred(Y,t[use],tb,hel(t[use])); ra_=np.degrees(np.arctan2(q[:,:,1],q[:,:,0]))%360; de_=np.degrees(np.arcsin(q[:,:,2])); x,y=w.all_world2pix(ra_.ravel(),de_.ravel(),0,quiet=True); x,y=x.reshape(ra_.shape),y.reshape(ra_.shape); TL.append((t[use],C[use],V[use],w,ref,np.hypot(x-(C.shape[2]-1)/2,y-(C.shape[1]-1)/2),x,y))
        if not TL: print('no data for piece',j); continue
        for h,z in enumerate(TL):
            near=np.ones(z[5].shape,bool)
            for h2,z2 in enumerate(TL):
                if h2==h: continue
                jj=np.abs(z2[0][None]-z[0][:,None]).argmin(1); o_=z2[5][:,jj]; near&=(z[5]<o_)|((z[5]==o_)&(h<h2))
            P.append((*z[:5],near)); A.append((z[6],z[7]))
        print('piece %d day %.2f to %.2f tiles %d of %d frames %d'%(j,tg[k]-tb,tg[k2]-tb,len(TL),len(cen),len(TL[0][0])),flush=True)
    s,f,v=stack(P,A); j=s.argmax(); o=np.argsort(b.rho.values); m_=len(P)//2; dx=[np.median(a[o[-len(o)//8:]].mean(1))-np.median(a[o[:len(o)//8]].mean(1)) for a in A[m_]]; pa=np.arctan2(dx[1],dx[0])+np.pi/2; print('family line %.0f px long at the middle tile'%np.hypot(*dx),'covered part of the orbits %.2f'%np.mean(v>.7*np.quantile(v,.95))); rng=np.random.default_rng(1); N_=[]
    for r_,th in [(x*sg,pa) for x in np.arange(5,30,1.) for sg in (1,-1)]: N_.append(stack(P,A,(r_*np.cos(th),r_*np.sin(th)))[0].max())
    N_=np.array(N_); fr=[]; e=b.iloc[j]; print('BEST S/N %.2f T %.2f orbit rho %.3f rd %.4f a %.3f e %.3f i %.2f q %.2f dchi2 %.1f | null max of %d: median %.2f 95%% %.2f max %.2f'%(s[j],20.44-2.5*np.log10(max(f[j],1e-3)),e.rho,e.rd,e.a,e.e,e.i,e.q,e.chi2-b.chi2.min(),len(N_),np.median(N_),np.quantile(N_,.95),N_.max()))
    o=np.argsort(-s)[:4000]; near=b.iloc[o][s[o]>s[j]-1.5]; print('orbits within 1.5 of the peak: rho %.3f to %.3f, a %.2f to %.2f, i %.1f to %.1f'%(near.rho.min(),near.rho.max(),near.a.min(),near.a.max(),near.i.min(),near.i.max())); json.dump(dict(id=sid,sector=sec,W=W,sn=float(s[j]),null=N_.tolist(),y=Y[j].tolist(),te=te,tb=tb,T=float(20.44-2.5*np.log10(max(f[j],1e-3)))),open(TD+f'{-sid}_{sec}_{W:g}.json','w'))
    x,y=A[0]; 
    for i,p in enumerate(P):                                # light by half days for the best orbit
        x,y=A[i]; tt=p[0]-tb
        for a in np.arange(np.floor(tt[0]*2)/2,tt[-1],.5):
            m=(tt>=a)&(tt<a+.5)
            if m.sum()<6: continue
            q=list(p); q[5]=p[5][j:j+1]&m[None]; u=stack([tuple(q)],[(x[j:j+1],y[j:j+1])]); print('  day %.1f n %d S/N %.1f'%(a,m.sum(),u[0][0]),end='')
    print()
