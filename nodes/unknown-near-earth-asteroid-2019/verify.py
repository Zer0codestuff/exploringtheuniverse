"""Re-derives the headline numbers from public data, all downloaded again: Gaia DR4 rows (ESA archive), TESS full frame images (MAST public bucket, only the rows needed),
SkyMapper DR4 cutouts, ZTF difference images (IRSA), planet positions (JPL DE440s) and the place of TESS (JPL Horizons). About 1.5 GB and 10 to 20 minutes.
Files used from this folder: orbit.json (state vector and covariance of the final orbit) and narrow_orbits.csv (orbits allowed by Gaia alone)."""
import io,json,os,re,sys,time,urllib.parse,warnings; warnings.filterwarnings('ignore')
import numpy as np,pandas as pd,requests; from concurrent.futures import ThreadPoolExecutor; from scipy.integrate import solve_ivp; from scipy.interpolate import CubicSpline; from scipy.signal import fftconvolve; from astropy.io import fits; from astropy.wcs import WCS
H=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(H,'cache'); os.makedirs(C,exist_ok=True); JD=2455197.5; AU=149597870.7; CL=299792.458*86400/AU; AS=206264.806; TT=69.184/86400; R0={'User-Agent':'python-requests'}; bad=[]
def claim(ok,text): print(('OK    ' if ok else 'FAIL  ')+text,flush=True); bad.append(text) if not ok else None
def get(u,tries=6,**k):
    for a in range(tries):
        try:
            r=requests.get(u,timeout=300,**k)
            if r.status_code in (200,206): return r
        except requests.RequestException: pass
        time.sleep(4*(a+1))
    raise RuntimeError('no answer from '+u)
def cached(name,f):
    p=os.path.join(C,name)
    if not os.path.exists(p): b=f(); open(p+'.part','wb').write(b); os.replace(p+'.part',p)
    return p
# ---------------------------------------------------------------- planets, integration, sky place
from jplephem.spk import SPK
K=SPK.open(cached('de440s.bsp',lambda:get('https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp').content))
GMk=dict(sun=132712440041.279419,me=22031.868551,ve=324858.592,ea=398600.435507,mo=4902.800118,ma=42828.375816,ju=126712764.1,sa=37940584.8418,ur=5794556.4,ne=6836527.10058); GM=np.array(list(GMk.values()))*86400**2/AU**3
def planets(t): j=np.asarray(t)+JD; b=K[0,3].compute(j); return np.array([K[0,10].compute(j),K[0,1].compute(j),K[0,2].compute(j),b+K[3,399].compute(j),b+K[3,301].compute(j)]+[K[0,i].compute(j) for i in range(4,9)])/AU
_g=np.arange(-23000,43000,.25); _t=None
def table(a,b):
    global _t
    t=np.arange(a-1,b+1.01,.125); _t=(t[0],CubicSpline(t,planets(t).transpose(2,0,1),axis=0))
def rhs(t,y):
    Y=y.reshape(-1,6); P=_t[1](t); d=P[:,None]-Y[None,:,:3]; r2=(d**2).sum(2); a=(GM[:,None,None]*d/(r2**1.5)[:,:,None]).sum(0); s=-d[0]; r=np.sqrt(r2[0]); v=Y[:,3:]-_t[1](t,1)[0]; g=GM[0]/CL**2/r[:,None]**3; a=a+g*((4*GM[0]/r[:,None]-(v**2).sum(1)[:,None])*s+4*(s*v).sum(1)[:,None]*v); return np.c_[Y[:,3:],a].ravel()
def prop(t0,Y,ts):
    Y=np.atleast_2d(Y); ts=np.atleast_1d(ts); o=np.zeros((len(ts),)+Y.shape)
    for q in (ts>=t0,ts<t0):
        if q.any(): i=np.flatnonzero(q); i=i[np.argsort(abs(ts[i]-t0))]; o[i]=solve_ivp(rhs,(t0,ts[i[-1]] if ts[i[-1]]!=t0 else t0+1e-9),Y.ravel(),method='DOP853',rtol=1e-11,atol=1e-14,t_eval=ts[i],max_step=20).y.T.reshape(len(i),*Y.shape)
    return o
def place(Y,t0,t,obs):      # unit vector and distance with light time
    X=prop(t0,Y,t); d=X[:,:,:3]-obs[:,None]; r=np.linalg.norm(d,axis=2)
    for _ in range(2): d=X[:,:,:3]-(r/CL)[:,:,None]*X[:,:,3:]-obs[:,None]; r=np.linalg.norm(d,axis=2)
    u=d/r[:,:,None]; Sn=np.array([planets(x)[0] for x in t]); h=obs-Sn; ro=np.linalg.norm(h,axis=1); e=(h/ro[:,None])[:,None]; q=X[:,:,:3]-Sn[:,None]; q=q/np.linalg.norm(q,axis=2)[:,:,None]      # bending of light by the Sun, 4 to 10 mas, is in the Gaia places
    g=2*9.8706e-9/ro[:,None]/(1+(q*e).sum(2)); u=u+g[:,:,None]*((u*q).sum(2)[:,:,None]*e-(e*u).sum(2)[:,:,None]*q); return u/np.linalg.norm(u,axis=2)[:,:,None],r
rd=lambda u:(np.degrees(np.arctan2(u[...,1],u[...,0]))%360,np.degrees(np.arcsin(u[...,2])))
ph=lambda al:-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22))
orb=json.load(open(os.path.join(H,'orbit.json'))); y0,t0,Cv=np.array(orb['y']),orb['t0'],np.array(orb['C']); ST=np.array(orb['step']); table(t0-10,t0+45)
def station(lon,rc,rs,t):   # observatory (parallax constants) in the equatorial frame of date, good to 0.1 km
    from astropy.coordinates import EarthLocation; from astropy.time import Time; import astropy.units as u; from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
    k=6378.137; loc=EarthLocation.from_geocentric(k*rc*np.cos(np.radians(lon)),k*rc*np.sin(np.radians(lon)),k*rs,unit=u.km); return np.array([loc.get_gcrs_posvel(Time(JD+x,format='jd',scale='tdb'))[0].xyz.to_value(u.km) for x in t])/AU
earth=lambda t:np.array([planets(x)[3] for x in t])
# ---------------------------------------------------------------- 1. Gaia
print('1. Gaia DR4'); q="select epoch,ra,dec,position_angle_scan,x_gaia,y_gaia,z_gaia,g_mag,denomination from gaiadr4.sso_observation join gaiadr4.sso_source using (source_id) where source_id=-4157684062"
def gaia():
    for tb in (q,q.replace(',denomination','').replace(' join gaiadr4.sso_source using (source_id)','')):
        try: return get('https://gea.esac.esa.int/tap-server/tap/sync',tries=4,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=tb)).content
        except RuntimeError: pass
    raise RuntimeError('Gaia archive')
g=pd.read_csv(cached('gaia.csv',gaia)).dropna(subset=['ra']).sort_values('epoch'); tg=g.epoch.values-1.550505e-8*(g.epoch.values+JD-2443144.5003725); u,r=place(y0,t0,tg,g[['x_gaia','y_gaia','z_gaia']].values/(1+1.550505e-8)); a,d=rd(u[:,0]); P=np.radians(g.position_angle_scan.values); x,y=(g.ra.values-a)*np.cos(np.radians(d))*3.6e6,(g.dec.values-d)*3.6e6; al=x*np.sin(P)+y*np.cos(P); n_tr=1+int((np.diff(tg)>.01).sum()); G=g.g_mag.median()
claim(n_tr==3 and len(g)>=20,f'{len(g)} positions in {n_tr} transits within {24*np.ptp(tg):.1f} hours, G = {G:.2f}'); claim(np.std(al)<9 and abs(np.mean(al))<4,f'final orbit against Gaia along the scan: scatter {np.std(al):.2f} mas, mean {np.mean(al):.2f} mas (expected 7 mas for one CCD at this brightness)')
# ---------------------------------------------------------------- 2. TESS
print('2. TESS sector 10, camera 2'); B='https://stpubdata.s3.amazonaws.com/'
def lst(day,c): return re.findall(r'<Key>([^<]*ffic\.fits)</Key>',get(B,params={'list-type':2,'prefix':f'tess/public/ffi/s0010/2019/{day:03d}/2-{c}/'}).text)
hz=get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND="'-95'",OBJ_DATA='NO',EPHEM_TYPE='VECTORS',CENTER="'500@0'",REF_PLANE='FRAME',OUT_UNITS='AU-D',VEC_TABLE='1',CSV_FORMAT='YES',TIME_TYPE='TDB',START_TIME=f"'JD{JD+t0-6:.4f}'",STOP_TIME=f"'JD{JD+t0+15:.4f}'",STEP_SIZE="'2h'")).text; z=np.array([[float(v) for v in l.split(',')[:1]+l.split(',')[2:5]] for l in hz.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]); tess=CubicSpline(z[:,0]-JD,z[:,1:])
def head(k):
    b=get(B+k,headers={'Range':'bytes=0-57599'}).content; f=fits.open(io.BytesIO(b),ignore_missing_end=True); h=f[1].header; return dict(k=k,t=(h['TSTART']+h['TSTOP'])/2+2457000-JD-h['BARYCORR'],q=h.get('DQUALITY',0),nx=h['NAXIS1'],ny=h['NAXIS2'],off=f[1].fileinfo()['datLoc'],h=h)
nar=pd.read_csv(os.path.join(H,'narrow_orbits.csv')); LAG=np.array([0,-12,-6,-4,-2,2,4,6,12])/24.; HW=14; seen=[]; W=((93,1,-.2,1.8),(90,1,-3.2,-.2),(91,1,-3.2,-.2),(92,1,-3.2,-.2),(94,1,-.2,1.8),(97,2,3.8,5.2),(98,2,3.8,5.2),(102,2,8.8,12.4),(103,2,8.8,12.4),(104,2,8.8,12.4),(105,2,8.8,12.4))
def strip(m,y1,y2):
    a=m['off']+4*m['nx']*y1; b=a+4*m['nx']*(y2-y1); return np.frombuffer(get(B+m['k'],headers={'Range':f'bytes={a}-{b-1}'}).content,'>f4').reshape(y2-y1,m['nx']).astype('f4')
def tmpl(fx,fy,vx,vy,s=1.1): e=np.arange(-HW,HW+1); m=max(3,int(np.ceil(np.hypot(vx,vy)/.7))); w=(np.arange(m)+.5)/m-.5; return np.einsum('ky,kx->yx',np.exp(-(e[None]-fy-(w*vy)[:,None])**2/2/s**2),np.exp(-(e[None]-fx-(w*vx)[:,None])**2/2/s**2))/m/(2*np.pi*s*s)
off=[(0.,0.)]+[(r*np.cos(x),r*np.sin(x)) for r in (6,7.5,9,10.5) for x in np.arange(20)*np.pi/10]; acc={k:np.zeros((len(off),2)) for k in 'abcd'}; lag=np.zeros((len(LAG),2)); na=np.zeros((len(nar),2)); nf=0
if __name__!='__main__': W=()
for day,c,d0,d1 in W:
    with ThreadPoolExecutor(8) as ex: M=sorted(ex.map(head,lst(day,c)),key=lambda m:m['t']); 
    M=[m for m in M if m['q']==0 and m['t']-t0>-3.5]; 
    if len(M)<16: print('   day',day,'only',len(M)); continue
    t=np.array([m['t'] for m in M]); wc=WCS(M[len(M)//2]['h']); px=lambda Y,tt:wc.all_world2pix(np.c_[rd(place(Y,t0,tt,tess(tt))[0][:,0])],0).T; X0,Y0=px(y0,t); X1,Y1=px(y0,t+.01); vx,vy=(X1-X0)/.01/48,(Y1-Y0)/.01/48; near=(day in (93,94)); L0=[px(y0,t+l) for l in LAG]; N_=[px(nar.loc[i,[f'y{k}' for k in range(6)]].values.astype(float),t) for i in range(len(nar))] if near else []
    ally=np.concatenate([p[1] for p in L0+N_]); y1,y2=max(int(np.nanmin(ally))-HW-3,0),min(int(np.nanmax(ally))+HW+4,2048)
    with ThreadPoolExecutor(8) as ex: S=np.stack(list(ex.map(lambda m:strip(m,y1,y2),M)))
    ref=np.median(S,0); S=S-ref; S-=np.median(S,axis=2,keepdims=True); sg=1.4826*np.median(abs(S),0); gy,gx=np.gradient(ref); base=ref-np.percentile(ref,20); sg=np.sqrt(sg**2+.3**2+(.01*np.maximum(base,0))**2+(.02*np.hypot(gx,gy))**2); sg[base>80]=1e3
    def add(x,yy,k,o=(0.,0.)):
        ix,iy=int(round(x)),int(round(yy))-y1
        if not (44+HW+2<ix<2092-HW-2 and HW<=iy<S.shape[1]-HW): return 0.,0.
        s=np.s_[iy-HW:iy+HW+1,ix-HW:ix+HW+1]; im=S[k][s]; v=sg[s]; im=np.clip(im-np.median(im),-8*v,8*v); out=[]
        for ox,oy in ([o] if isinstance(o,tuple) else o): p=tmpl(x-ix+ox,yy+0-(iy+y1)+oy,vx[k],vy[k]); out.append(((p*im/v**2).sum(),(p*p/v**2).sum()))
        return out[0] if isinstance(o,tuple) else np.array(out)
    for k in range(len(M)):
        if not d0<=t[k]-t0<d1: continue
        a_=add(X0[k],Y0[k],k,off); kk='abcd'[0 if d1<0 else 1 if d1<2 else 2 if d1<6 else 3]; nf+=1
        if np.ndim(a_)==2: acc[kk]+=a_
        for i,p in enumerate(L0): lag[i]+=add(p[0][k],p[1][k],k)
        for i,p in enumerate(N_): na[i]+=add(p[0][k],p[1][k],k)
    print(f'   2019 day {day}: {len(M)} images, S/N so far',(sum(acc.values())[0,0]/np.sqrt(sum(acc.values())[0,1])).round(1),flush=True); del S
if W:
    sn=lambda a:a[...,0]/np.sqrt(np.maximum(a[...,1],1e-9)); A=sn(sum(acc.values())); per=[sn(acc[k])[0] for k in 'abcd']; l=sn(lag); m=sn(na); j=m.argmax()
    claim(A[0]>15,f'light at the predicted places in {nf} images: S/N {A[0]:.1f} (four periods: '+', '.join(f'{v:.1f}' for v in per)+')'); claim(A[1:].max()<6 and min(per)>5,f'80 places 6 to 10.5 pixels away: maximum S/N {A[1:].max():.1f}'); claim(abs(l[1:]).max()<7,f'same path 2 to 12 hours early or late: S/N between {l[1:].min():.1f} and {l[1:].max():.1f}'); claim(abs(nar.rho[j]-.110)<.003 and m[j]>4.5,f'{len(nar)} orbits allowed by Gaia alone, distance {nar.rho.min():.3f} to {nar.rho.max():.3f} au, 3 and 4 April: best S/N {m[j]:.1f} at {nar.rho[j]:.4f} au; S/N at the ends {m[0]:.1f}, {m[-1]:.1f}')
# ---------------------------------------------------------------- 3. SkyMapper
print('3. SkyMapper DR4, 8 April 2019')
from scipy.optimize import least_squares,nnls
def stars(a,d,rad,lim): return pd.read_csv(io.StringIO(get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f"select ra,dec,pmra,pmdec,phot_g_mean_mag as g from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a:.4f},{d:.4f},{rad})) and phot_g_mean_mag<{lim}")).text))
Gs=None
for band,im_,mjd in (('g','20190408132133-26',58581.55664),('r','20190408132333-26',58581.55803),('i','20190408132934-26',58581.56221)):
    t=np.array([mjd+k*50/86400-55197+TT for k in (0,1,2)]); a,d=rd(place(y0,t0,t,earth(t)+station(149.0642,.85559,-.51626,t))[0][:,0]); Gs=stars(a[1],d[1],.03,21.5) if Gs is None else Gs
    f=fits.open(cached(f'sm_{band}.fits',lambda:get('https://api.skymapper.nci.org.au/public/siap/dr4/get_image',params=dict(image=im_,format='fits',pos=f'{a[1]:.5f},{d[1]:.5f}',size='0.05,0.05')).content)); f=f[0] if f[0].data is not None else f[1]; im=f.data.astype(float); w=WCS(f.header); bg=np.nanmedian(im); sd=1.4826*np.nanmedian(abs(im-bg)); dt=2019.268-2017.5; k=Gs.pmra.notna(); X,Y=w.all_world2pix(np.c_[Gs.ra+np.where(k,Gs.pmra*dt,0)/3.6e6/np.cos(np.radians(Gs.dec)),Gs.dec+np.where(k,Gs.pmdec*dt,0)/3.6e6],0).T; Q=[]
    for x,y,m in zip(X,Y,Gs.g):          # width of the point image and small shift, from single bright stars
        if 14<m<18 and 15<x<im.shape[1]-15 and 15<y<im.shape[0]-15 and np.sort(np.hypot(X-x,Y-y))[1]>9: yy,xx=np.mgrid[int(y)-7:int(y)+8,int(x)-7:int(x)+8]; p=im[int(y)-7:int(y)+8,int(x)-7:int(x)+8]-bg; z=least_squares(lambda q:(q[3]*np.exp(-((xx-x-q[0])**2+(yy-y-q[1])**2)/2/q[2]**2)+q[4]-p).ravel(),[0,0,2.2,p.max(),0]).x; Q.append((z[0],z[1],abs(z[2]),2.5*np.log10(max(z[3]*2*np.pi*z[2]**2,1))+m))
    ox,oy,fs,zp=np.median(Q,0); B_=w.all_world2pix(np.c_[a,d],0); bx,by=B_[1]; v=B_[2]-B_[0]; r=22; ix,iy=int(round(bx)),int(round(by)); yy,xx=np.mgrid[iy-r:iy+r+1,ix-r:ix+r+1]; p=(im[iy-r:iy+r+1,ix-r:ix+r+1]-bg).ravel(); psf=lambda x,y:(np.exp(-((xx-x)**2+(yy-y)**2)/2/fs**2)/(2*np.pi*fs**2)).ravel(); near=np.hypot(X-bx,Y-by)<2*r; one=np.ones(len(p)); A0=np.stack([psf(x+ox,y+oy) for x,y in zip(X[near],Y[near])]+[one,-one],1); x0,_=nnls(A0,p); Qm,_=np.linalg.qr(A0[:,x0>0]); res=p-Qm@(Qm.T@p)
    def body_at(e,n): c=B_[1]+e*(w.all_world2pix([[a[1]+1/3600/np.cos(np.radians(d[1])),d[1]]],0)[0]-B_[1])+n*(w.all_world2pix([[a[1],d[1]+1/3600]],0)[0]-B_[1]); T=np.mean([psf(c[0]+ox+q*v[0],c[1]+oy+q*v[1]) for q in np.linspace(-.5,.5,7)],0); T=T-Qm@(Qm.T@T); return (T@res)/sd/np.sqrt(T@T),(T@res)/(T@T)
    s1,f1=body_at(0,0); best=max((body_at(e,n)[0],e,n) for e in np.arange(-1.5,1.6,.25) for n in np.arange(-1.5,1.6,.25)); claim(s1>6 and np.hypot(*best[1:])<1.2,f'{band}: body fitted together with {near.sum()} Gaia stars: S/N {s1:.1f} at the place of the orbit, G {zp-2.5*np.log10(f1):.2f}; best place {np.hypot(*best[1:]):.1f} arcsec away')
# ---------------------------------------------------------------- 4. ZTF
print('4. ZTF difference images, 2 to 5 May 2019'); tab=pd.read_csv(os.path.join(H,'ztf_images.csv')); num=den=0.; NU=np.zeros((400,2)); rng=np.random.default_rng(5); NO=rng.uniform(12,70,(len(tab),400,2))*rng.choice([-1,1],(len(tab),400,2))
for i,x in tab.iterrows():
    f=fits.open(cached(os.path.basename(x.file),lambda:get('https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/'+x.file).content)); f=f[1] if len(f)>1 else f[0]; im=f.data.astype(float); w=WCS(f.header); t=np.array([x.jd+k*15/86400-JD+TT+0. for k in (0,1,2)]); o=earth(t)+station(243.14022,.836325,.546877,t); a,d=rd(place(y0,t0,t,o)[0][:,0]); X,Y=w.all_world2pix(np.c_[a,d],0).T; x0,y1=max(int(X[1])-150,0),max(int(Y[1])-150,0); c=im[y1:int(Y[1])+151,x0:int(X[1])+151]; bad_=~np.isfinite(c)|(c<-1e20); u_,n_=np.unique(c[~bad_],return_counts=True); bad_|=(c==u_[n_.argmax()]) if n_.max()>400 else False
    s_=get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f"select ra,dec,phot_g_mean_mag as g from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a[1]:.4f},{d[1]:.4f},0.07)) and phot_g_mean_mag<20.5")).text; S_=pd.read_csv(io.StringIO(s_)); sx,sy=w.all_world2pix(S_[['ra','dec']].values,0).T; yy,xx=np.mgrid[:c.shape[0],:c.shape[1]]
    for p,q_,gm in zip(sx-x0,sy-y1,S_.g): r_=2.2+max(0,(18.5-gm)*1.1); bad_|=(xx-p)**2+(yy-q_)**2<r_*r_ if -20<p<c.shape[1]+20 and -20<q_<c.shape[0]+20 else False
    md=np.median(c[~bad_]); sd=1.4826*np.median(abs(c[~bad_]-md)); c=np.where(bad_,0,np.clip(c-md,-6*sd,None)); e=np.arange(-13,14); gx,gy=np.meshgrid(e,e); sq=max(float(f.header.get('SEEING',2.2)),1.6)/2.3548; T=np.mean([np.exp(-((gx-k*(X[2]-X[0]))**2+(gy-k*(Y[2]-Y[0]))**2)/2/sq**2) for k in np.linspace(-.5,.5,21)],0); T/=T.sum(); A=fftconvolve(c,T[::-1,::-1],'same')/sd**2; V=fftconvolve((~bad_).astype(float),T[::-1,::-1]**2,'same')/sd**2; F=10**(-.4*(x.mag_hg-x.zp)); full=(T**2).sum()/sd**2
    def at(ox,oy):
        ix,iy=int(round(X[1]-x0+ox)),int(round(Y[1]-y1+oy)); return (A[iy,ix]*F,V[iy,ix]*F*F) if 0<=ix<A.shape[1] and 0<=iy<A.shape[0] and V[iy,ix]>.5*full else (0.,0.)
    n,v=max((at(p,q_) for p in (-1,0,1) for q_ in (-1,0,1)),key=lambda q:q[0]/np.sqrt(q[1]+1e-9)); num+=n; den+=v; print(f'   {x.jd:.3f} {x["filter"]}: S/N {n/np.sqrt(v+1e-9):.1f}, light over the H, G prediction {n/max(v,1e-9):.3f}',flush=True)
    for k in range(400): NU[k]+=max((at(*(NO[i,k]+[p,q_])) for p in (-1,0,1) for q_ in (-1,0,1)),key=lambda q:min(q[0]/np.sqrt(q[1]+1e-9),6))
nz=NU[:,0]/np.sqrt(NU[:,1]+1e-9); S=num/np.sqrt(den); claim(S>7 and np.mean(nz>=S)<.02,f'stack at the places of the orbit: S/N {S:.1f}; 400 sets of moved places: 99% below {np.quantile(nz,.99):.1f}, share as good {np.mean(nz>=S):.4f}'); claim(.05<num/den<.2,f'{-2.5*np.log10(num/den):.1f} mag fainter than the H, G law predicts from April')
# ---------------------------------------------------------------- 5. orbit, size, approaches
print('5. Orbit and approaches'); S0=planets(t0); v=(planets(t0+.5)[0]-planets(t0-.5)[0]); eps=np.radians(84381.448/3600); R=np.array([[1,0,0],[0,np.cos(eps),np.sin(eps)],[0,-np.sin(eps),np.cos(eps)]]); p,w=R@(y0[:3]-S0[0]),R@(y0[3:]-v); r=np.linalg.norm(p); a=1/(2/r-w@w/GM[0]); h=np.cross(p,w); e=np.linalg.norm(np.cross(w,h)/GM[0]-p/r); inc=np.degrees(np.arccos(h[2]/np.linalg.norm(h))); claim(abs(a-1.4714)<.0003 and abs(e-.3159)<.0002 and abs(inc-11.426)<.003,f'a {a:.4f} au, e {e:.4f}, i {inc:.3f} deg, perihelion {a*(1-e):.4f} au')
tt=np.arange(t0+20,t0+27,.02); X=prop(t0,y0,tt)[:,0,:3]; E=earth(tt); q_=np.linalg.norm(X-E,axis=1); j=q_.argmin(); claim(abs(q_[j]-.0238)<.0002,f'closest approach {q_[j]:.4f} au = {q_[j]*AU/384400:.1f} lunar distances on '+(pd.Timestamp('2010-01-01')+pd.Timedelta(days=tt[j])).strftime('%Y-%m-%d'))
n=int(os.environ.get('CLONES','12')); Y=np.random.default_rng(1).multivariate_normal(np.zeros(6),Cv,n,method='svd')*ST+y0; t1=(pd.Timestamp('2101-06-15')-pd.Timestamp('2010-01-01')).days; res={}; cur=t0
for name,(a_,b_) in {'2035':('2035-03-15','2035-06-15'),'2101':('2101-03-15','2101-06-15')}.items():
    a_,b_=[(pd.Timestamp(q)-pd.Timestamp('2010-01-01')).days*1. for q in (a_,b_)]; table(cur-2,b_+1); Y=prop(cur,Y,np.array([a_]))[0]; T_=np.arange(a_,b_,.05); r=np.linalg.norm(prop(a_,Y,T_)[:,:,:3]-_t[1](T_)[:,3][:,None],axis=2); res[name]=r.min(0); Y=prop(a_,Y,np.array([b_]))[0]; cur=b_
claim(.0175<res['2035'].min() and res['2035'].max()<.0235,f'{n} clones: approach of spring 2035 at {res["2035"].min():.4f} to {res["2035"].max():.4f} au'); claim(.013<res['2101'].min() and res['2101'].max()<.019,f'spring 2101 at {res["2101"].min():.4f} to {res["2101"].max():.4f} au')
print('all claims reproduced' if not bad else f'{len(bad)} CLAIMS FAILED'); sys.exit(len(bad)>0)
