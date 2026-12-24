"""One CCD of a DECam image at a predicted place: body and Gaia stars fitted together. Prediction is written to decam/pred_img.csv before the image is opened. Null: the same fit at 200 random places of the same CCD part, at least 3 arcsec from every Gaia star.
unk_decimg.py NAME MD5PREFIX.. (objects A to G, exposures of decam/hits_objects.csv)"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,os,time,requests,glob,unk_ztf as Z,unk_link as L; from astropy.io import fits; from astropy.wcs import WCS; from gdr4.tap import tap; import warnings; warnings.filterwarnings('ignore'); D='data/solarsystem/unk/'; I=D+'decam/img/'; os.makedirs(I,exist_ok=True)
lay=pd.read_csv(D+'decam/layout.csv'); LAY={int(r.ccd):(r.x0,r.x1,r.y0,r.y1) for r in lay.itertuples()}
for k in range(1,26): LAY.setdefault(63-k,(-LAY[k][1],-LAY[k][0],-LAY[k][3],-LAY[k][2]))
def tan(ra,de,r0,d0): a,d,a0,e=map(np.radians,(ra,de,r0,d0)); c=np.sin(e)*np.sin(d)+np.cos(e)*np.cos(d)*np.cos(a-a0); return np.degrees(np.cos(d)*np.sin(a-a0)/c),np.degrees((np.cos(e)*np.sin(d)-np.sin(e)*np.cos(d)*np.cos(a-a0))/c)
def fetch(md5,rc,dc,ra,de):
    'the extension that contains the place (extension numbers differ by one or two between years)'
    x,y=tan(ra,de,rc,dc); c=[k for k,v in LAY.items() if v[0]-.01<x<v[1]+.01 and v[2]-.01<y<v[3]+.01]
    if not c: return None,'no chip at %.3f %.3f'%(x,y)
    c=min(c,key=lambda k:abs((LAY[k][0]+LAY[k][1])/2-x)/.15+abs((LAY[k][2]+LAY[k][3])/2-y)/.075); tried=[]; e=c
    for _ in range(3):
        f=I+f'{md5[:12]}_{e}.fits.fz'
        if not os.path.exists(f):
            r=requests.get(f'https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus=0,{e}',timeout=600)
            if r.status_code!=200: return None,f'http {r.status_code}'
            open(f,'wb').write(r.content)
        h=fits.open(f); n=h[1].header['CCDNUM']; tried.append((e,n)); w=WCS(h[1].header); px=w.all_world2pix([[ra,de]],0,quiet=True)[0]; ny,nx=h[1].shape
        if 20<px[0]<nx-20 and 20<px[1]<ny-20: return (h,w,px,n),'ok'
        if n==c: return None,f'place on the edge or in a gap: {px.round()}'
        e+=c-n
    return None,f'extensions {tried}'
def stars(ra,de,r,yr):
    g=tap(f"select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag as g,phot_bp_mean_mag-phot_rp_mean_mag as c from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra:.4f},{de:.4f},{r}))"); g.columns=[c.lower() for c in g.columns]; dt=yr-2017.5; pr,pd_=g.pmra.fillna(0),g.pmdec.fillna(0); return g.assign(ra=g.ra+pr*dt/3.6e6/np.cos(np.radians(g.dec)),dec=g.dec+pd_*dt/3.6e6)
def tmpl(sh,x,y,s,mot):
    ny,nx=sh; yy,xx=np.mgrid[:ny,:nx]; L_=np.hypot(*mot); m=max(1,int(np.ceil(L_/.7))); u=(np.arange(m)+.5)/m-.5; o=np.zeros(sh)
    for k in u: r2=(xx-x-k*mot[0])**2+(yy-y-k*mot[1])**2; o+=(1+r2/s**2)**-3.
    return o/m*2/np.pi/s**2
def measure(q,ra,de,mot_as,yr,half=45,reach=6.):
    """returns dict: offset (arcsec E, N), S/N, magnitude against Gaia G of the stars, null quantiles"""
    h,w,px,n=q; im=h[1].data.astype(float); im=np.where(np.isfinite(im),im,np.nan); g=stars(ra,de,.055,yr); X,Y=w.all_world2pix(g.ra,g.dec,0,quiet=True); g['x'],g['y']=X,Y; ny,nx=im.shape; b=g[(g.x>30)&(g.x<nx-30)&(g.y>30)&(g.y<ny-30)&(g.g.between(16.5,19.8))].copy(); from scipy.optimize import least_squares
    iso=[all(np.hypot(g.x-r.x,g.y-r.y)[(g.source_id!=r.source_id)&(g.g<r.g+3)]>14) for r in b.itertuples()]; b=b[iso]; F_=[]
    for r in b.head(60).itertuples():
        ix,iy=int(round(r.x)),int(round(r.y)); c=im[iy-12:iy+13,ix-12:ix+13]; 
        if c.shape!=(25,25) or not np.isfinite(c).all(): continue
        bg=np.median(c); f=lambda p:((p[0]*tmpl(c.shape,12+r.x-ix+p[1],12+r.y-iy+p[2],p[3],(0,0))+p[4]-c)).ravel()
        try: z=least_squares(f,[c.sum()-625*bg,0,0,5.,bg],loss='soft_l1',f_scale=5*1.48*np.median(abs(c-bg))+1).x
        except Exception: continue
        F_.append((r.g,r.c,*z))
    F_=pd.DataFrame(F_,columns=['g','c','f','dx','dy','s','bg']); F_=F_[(F_.f>0)&(F_.dx.abs()<4)&(F_.dy.abs()<4)]; s=F_.s.abs().median(); ox,oy=F_.dx.median(),F_.dy.median(); zp=(F_.g+2.5*np.log10(F_.f)).median(); nst=len(F_); w1=w.all_world2pix([[ra+mot_as[0]/3600/np.cos(np.radians(de)),de+mot_as[1]/3600]],0,quiet=True)[0]-px
    sc=np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))*3600 if np.isfinite(w.pixel_scale_matrix).all() else .263
    def fit(x0,y0,free=True):
        ix,iy=int(round(x0)),int(round(y0)); hs=int(20+max(0,reach-6)); c=np.full((2*hs+1,)*2,np.nan); a0,b0=max(iy-hs,0),max(ix-hs,0); cc=im[a0:max(iy+hs+1,0),b0:max(ix+hs+1,0)]; c[a0-iy+hs:a0-iy+hs+cc.shape[0],b0-ix+hs:b0-ix+hs+cc.shape[1]]=cc
        if np.isnan(c).mean()>.45: return None
        ok=np.isfinite(c); near=g[(np.abs(g.x-ix)<hs+12)&(np.abs(g.y-iy)<hs+12)]; B=[np.ones(c.shape)]+[tmpl(c.shape,hs+r.x+ox-ix,hs+r.y+oy-iy,s,(0,0)) for r in near.itertuples()]; sd=1.4826*np.nanmedian(np.abs(c-np.nanmedian(c)))
        ga=max(sd**2/max(np.nanmedian(c),1),.2); var=sd**2+np.maximum(np.nan_to_num(c)-np.nanmedian(c),0)*ga; wt=np.where(ok,1/np.sqrt(var),0); A0=np.stack([(t*wt).ravel() for t in B],1); yv=(np.nan_to_num(c)*wt).ravel(); Qm,_=np.linalg.qr(A0); r0=yv-Qm@(Qm.T@yv); best=None
        G_=np.arange(-reach,reach+.1,1.) if free else [0.]
        def sn(dx,dy): t=(tmpl(c.shape,hs+x0+ox-ix+dx,hs+y0+oy-iy+dy,s,w1)*wt).ravel(); t=t-Qm@(Qm.T@t); v=t@t; return (t@r0)/np.sqrt(v),(t@r0)/v
        if free:
            from scipy.signal import fftconvolve as fc
            T0=tmpl((25,25),12,12,s,w1); num=fc(r0.reshape(c.shape)*wt,T0[::-1,::-1],mode='same'); den=fc(wt**2,T0[::-1,::-1]**2,mode='same'); mp=num/np.sqrt(np.maximum(den,1e-12)); yy,xx=np.mgrid[:c.shape[0],:c.shape[1]]; ddx,ddy=xx-(hs+x0+ox-ix),yy-(hs+y0+oy-iy); mp=np.where((np.abs(ddx)<=reach)&(np.abs(ddy)<=reach),mp,-1e9); M=[]
            for _ in range(3): i_=np.unravel_index(mp.argmax(),mp.shape); M.append((sn(ddx[i_],ddy[i_])[0],ddx[i_],ddy[i_])); mp=np.where(np.hypot(xx-i_[1],yy-i_[0])<5,-1e9,mp)
        else: M=[(sn(0.,0.)[0],0.,0.)]
        k=max(M)
        for st in (.5,.2,.05): k=max([(sn(k[1]+a*st,k[2]+b*st)[0],k[1]+a*st,k[2]+b*st) for a in (-1,0,1,-2,2) for b in (-1,0,1,-2,2)]) if free else k
        return k[0],k[1],k[2],sn(k[1],k[2])[1]
    r=fit(px[0],px[1]); 
    if r is None: return None
    rng=np.random.default_rng(1); N=[]; NG=[]; tr=0
    while len(N)<120 and tr<4000:
        tr+=1
        x0,y0=px[0]+rng.uniform(-400,400),px[1]+rng.uniform(-400,400)
        if not(30<x0<nx-30 and 30<y0<ny-30) or np.hypot(x0-px[0],y0-px[1])<25 : continue
        if np.hypot(g.x-x0,g.y-y0).min()<14: continue
        v=fit(x0,y0)
        if v: N.append(v[0]); NG.append(zp-2.5*np.log10(max(v[3],1e-9)))
    a1,d1=w.all_pix2world([[px[0]+r[1],px[1]+r[2]]],0)[0]; near=np.hypot(g.x-px[0],g.y-px[1]); return dict(ccd=n,x=px[0],y=px[1],sn=r[0],dE=(a1-ra)*np.cos(np.radians(de))*3600,dN=(d1-de)*3600,G=zp-2.5*np.log10(r[3]) if r[3]>0 else np.nan,fwhm=1.02*abs(s)*sc,nstar=nst,nullG=np.array(NG),null95=np.quantile(N,.95),nullmax=max(N),nnull=len(N),star_arcsec=near.min()*sc,star_g=g.g.values[near.values.argmin()],ra=a1,dec=d1)
if __name__=='__main__':
    n=sys.argv[1]; s=Z.load(n); H=Z.Hmag(s); o=pd.read_csv(D+'decam/hits_objects.csv'); o=o[(o.name==n)&(o.instrument=='decam')]; o['file']=o.archive_filename.str.split('/').str[-1]; o['key']=o.file.str[:17]; o=o.sort_values('file').drop_duplicates('key',keep='last'); o=o[o.key.str.contains('|'.join(sys.argv[2:]))].sort_values('G') if len(sys.argv)>2 else o.sort_values('G'); f=D+'decam/pred_img.csv'
    for x in o.itertuples():
        t=x.t; e=Z.eph(s,np.array([t,t+.01]),'W84'); ra,de=e[0][0],e[1][0]; mv=np.array([(e[0][1]-e[0][0])*np.cos(np.radians(de)),e[1][1]-e[1][0]])*3600/864*x.exposure; G=H+5*np.log10(e[2][0]*e[3][0])+Z.phase(e[4][:1])[0]
        open(f,'a').write(','.join(map(str,(n,x.file,time.strftime('%F %T'),round(t,6),round(ra,6),round(de,6),round(G,2),round(e[5][0],2))))+'\n')
        q,msg=fetch(x.md5sum,x.ra_center,x.dec_center,ra,de)
        if q is None: print(n,x.key,x.ifilter[:2],'G %.2f'%G,msg,flush=True); continue
        m=measure(q,ra,de,mv,2010+t/365.25)
        if m is None: print(n,x.key,'edge'); continue
        print(n,x.key,x.ifilter[:2],'pred G %.2f sig %.2f | S/N %.1f (null 95%% %.1f max %.1f of %d) offset E %.2f N %.2f arcsec G* %.2f fwhm %.2f stars %d | nearest star %.1f arcsec g %.1f'%(G,e[5][0],m['sn'],m['null95'],m['nullmax'],m['nnull'],m['dE'],m['dN'],m['G'],m['fwhm'],m['nstar'],m['star_arcsec'],m['star_g']),flush=True); pd.DataFrame([dict(name=n,key=x.key,filt=x.ifilter[:2],t=t,predG=G,sig=e[5][0],pra=ra,pdec=de,**m)]).to_csv(D+'decam/img_meas.csv',mode='a',header=not os.path.exists(D+'decam/img_meas.csv'),index=False)
