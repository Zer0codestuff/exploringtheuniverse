"""Orbit growth through public ZTF difference images, always the image with the smallest predicted error next. Start: ztftrk_ID.json, or grow3/grow2 orbit. unk_ztfgrow.py ID [MAXSIG]
Place written to ztf_pred.csv before the image is opened. Search inside 4 sigma (at least 2 arcsec) on the matched-filter map; accepted when S/N above 4, magnitude within .8, joint chi2 +12 at most, and chance below 2% (400 random places of the same image, same search area). At the end the MPC tracklets. All images counted -> ztfgrow_ID.csv; orbit -> grow3_ID.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,time,unk_ztftrk as T,unk_link as L,unk_ztf as Z,unk_grow2 as GR; from astropy.io import fits; from astropy.wcs import WCS; from scipy.signal import fftconvolve; D=T.D; I=T.I; JD=T.JD; TT=T.TT
def put(S,t,ra,de,sig,lab):
    a,d=np.radians(ra),np.radians(de); o=L.Q.planets(t)[3]+L.Q.topo(['I41'],np.array([t]))[0]; S.add([t],o[None],L.uv(np.array([ra]),np.array([de])),np.array([[-np.sin(a),np.cos(a),0]]),np.array([[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]]),[sig],[sig],[lab])
def days(ra,de,t):
    f=I+f'd_{ra:.2f}_{de:.2f}_{t:.0f}.csv'
    if not os.path.exists(f): x=T.get('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',params=dict(POS=f'{ra:.5f},{de:.5f}',WHERE=f'obsjd>{JD+t-.5} AND obsjd<{JD+t+.5}',ct='csv')); open(f,'w').write(x.text if x else '')
    try: return pd.read_csv(f)
    except Exception: return pd.DataFrame()
_m={}
def maps(x):
    fd=f'{int(x.filefracday):014d}'; nm=f'ztf_{fd}_{int(x.field):06d}_{x.filtercode}_c{int(x.ccdid):02d}_o_q{int(x.qid)}_scimrefdiffimg.fits.fz'; f=I+nm
    if not os.path.exists(f):
        z=T.get(f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fd[:4]}/{fd[4:8]}/{fd[8:]}/{nm}')
        if z is None: return None
        open(f,'wb').write(z.content)
    try: h=fits.open(f)[1]; im=h.data.astype('f4')
    except Exception: return None
    return h,im
def measure(x,ra,de,reach,G):
    q=maps(x)
    if q is None: return None
    h,im=q; w=WCS(h.header); X,Y=w.all_world2pix([[ra,de]],0)[0]; ny,nx=im.shape; H=330
    if not(12<X<nx-13 and 12<Y<ny-13): return None
    a,b=max(int(Y)-H,0),max(int(X)-H,0); c=im[a:int(Y)+H,b:int(X)+H]; bad=~np.isfinite(c)|(c<-1e4); c=np.where(bad,0,c); c=c-np.median(c[~bad]); sd=1.4826*np.median(np.abs(c[~bad])); V=np.where(bad,0,1/sd**2); s=max(x.seeing,1.4)/1.01/2.355; n=int(4*s)+1; yy,xx=np.mgrid[-n:n+1,-n:n+1]; K=np.exp(-(xx**2+yy**2)/2/s**2); K/=K.sum(); A=fftconvolve(np.clip(c,-8*sd,None)*V,K,'same'); W=np.maximum(fftconvolve(V,K**2,'same'),1e-12); z=A/np.sqrt(W); z/=1.4826*np.median(np.abs(z)); rp=reach/1.01; R=int(np.ceil(rp)); g=np.arange(-R,R+1); gx,gy=np.meshgrid(g,g); m=np.hypot(gx,gy)<=rp; gx,gy=gx[m],gy[m]
    def best(x0,y0): u,v=np.rint(x0).astype(int)+gx,np.rint(y0).astype(int)+gy; ok=(u>1)&(v>1)&(u<z.shape[1]-2)&(v<z.shape[0]-2); u,v=u[ok],v[ok]; j=z[v,u].argmax(); return z[v[j],u[j]],u[j],v[j]
    if bad[int(Y)-a-3:int(Y)-a+4,int(X)-b-3:int(X)-b+4].mean()>.2: return None
    sn,u,v=best(X-b,Y-a); rng=np.random.default_rng(1); N=np.array([best(rng.uniform(R+3,z.shape[1]-R-3),rng.uniform(R+3,z.shape[0]-R-3))[0] for _ in range(400)]); p=z[v-1:v+2,u-1:u+2]; dx=.5*(p[1,2]-p[1,0])/max(2*p[1,1]-p[1,0]-p[1,2],1e-6); dy=.5*(p[2,1]-p[0,1])/max(2*p[1,1]-p[0,1]-p[2,1],1e-6); r,d=w.all_pix2world([[u+b+np.clip(dx,-.6,.6),v+a+np.clip(dy,-.6,.6)]],0)[0]; fl=A[v,u]/W[v,u]; zp=h.header.get('MAGZP',26.); return dict(sn=float(sn),ra=r,dec=d,mag=zp-2.5*np.log10(max(fl,1e-3)),chance=float((N>=sn).mean()),sigp=float(np.hypot(.12,.9*s*1.01/max(sn,1))),dE=(r-ra)*np.cos(np.radians(de))*3600,dN=(d-de)*3600,null95=float(np.quantile(N,.95)))
COL=dict(zg=.35,zr=-.1,zi=-.3)
def run(sid,maxsig=5.):
    g3=D+f'grow3_{-sid}.json'; tj=D+f'ztftrk_{-sid}.json'; f=D+f'ztfgrow_{-sid}.csv'; R=[]; done=set()
    if os.path.exists(g3) and any(str(l)[0] in 'TN' for l in json.load(open(g3))['labels']): import unk_imggrow as IG; S,j=IG.base(sid); im=pd.read_csv(D+f'decam/imggrow_{-sid}.csv'); [GR.put(S,pd.Series(dict(t=m.t,exposure=m.key)),pd.Series(dict(ra=m.ra,dec=m.dec)),.1) for m in im.itertuples() if m.ok]; j=json.load(open(g3)); y,t0=np.array(j['y']),j['t0']; s=L.solve(S,y,t0)
    else:
        q=json.load(open(tj)); b=max(q['best'],key=lambda b:b['S']); t0=q['tb']; y=np.array(b['y'])+np.r_[L.Q.planets(t0)[0],L.Q.planets(t0+.5)[0]-L.Q.planets(t0-.5)[0]]; S=L.Set().gaia([sid]); s=dict(y=y,t0=t0); first=True
        # first round: images of the blind search, places within 2.5 arcsec of the best orbit
        for tt in np.arange(np.floor(t0)-4,t0+5,1.):
            ra,de=Z.eph(dict(y=y,t0=t0,C=np.eye(6)*0,t=np.array([t0])),np.array([tt]),'I41')[:2]
            for x in days(ra[0],de[0],tt).itertuples() if len(days(ra[0],de[0],tt)) else []:
                t=x.obsjd+x.exptime/2/86400-JD+TT
                if x.maglimit<19.5 or x.pid in done: continue
                e=Z.eph(dict(y=y,t0=t0,C=np.eye(6)*0,t=np.array([t0])),np.array([t]),'I41'); done.add(x.pid); m=measure(x,e[0][0],e[1][0],2.5,0)
                if m is None: continue
                ok=m['sn']>4 and m['chance']<.03; R.append(dict(pid=x.pid,t=t,filt=x.filtercode,sig=0.,ok=ok,G=np.nan,dchi2=np.nan,**m))
                if ok: put(S,t,m['ra'],m['dec'],m['sigp'],f'Z{x.pid}')
        s=L.solve(S,y,t0,it=30); r=s['res']; n=len(s['t']); z=np.array([str(l)[0]=='Z' for l in s['lab']]); print('blind images used',z.sum(),L.show(s),'rms of the ZTF places in errors %.2f'%np.sqrt(np.mean(np.r_[r[:n][z],r[n:][z]]**2)),flush=True)
    s['H']=GR.Habs(sid,s); print(sid,'H %.2f'%s['H'],flush=True)
    if '-stop' in sys.argv: return s
    seen=set(); lim=maxsig
    while True:
        tg=np.arange(3000,6190,1.)+.35; e=Z.eph(s,tg); G=s['H']+5*np.log10(e[2]*e[3])+Z.phase(e[4]); ok=(e[1]>-30)&(e[6]>85)&(e[5]<lim)&(G<20.95); k=[i for i in np.flatnonzero(ok)[np.argsort(e[5][ok])] if tg[i] not in seen][:6]
        if not k: break
        for i in k:
            seen.add(tg[i]); d=days(e[0][i],e[1][i],tg[i]); n0=len(S.t)
            for x in (d.itertuples() if len(d) else []):
                t=x.obsjd+x.exptime/2/86400-JD+TT
                if x.pid in done or x.infobits>=2**25: continue
                p=Z.eph(s,np.array([t]),'I41'); Gx=s['H']+5*np.log10(p[2][0]*p[3][0])+Z.phase(p[4])[0]+COL[x.filtercode]; done.add(x.pid)
                if x.maglimit<Gx-.4: continue
                open(D+'ztf_pred.csv','a').write(f'{sid},{x.pid},{time.strftime("%F %T")},{t:.6f},{p[0][0]:.6f},{p[1][0]:.6f},{Gx:.2f},{p[5][0]:.2f}\n'); m=measure(x,p[0][0],p[1][0],max(2.,4*p[5][0]),Gx)
                if m is None: continue
                ok_=m['sn']>4 and abs(m['mag']-Gx)<.8 and m['chance']<.02; dc=np.nan
                if ok_:
                    put(S,t,m['ra'],m['dec'],m['sigp'],f'Z{x.pid}'); q=L.solve(S,s['y'],s['t0'],it=20); dc=q['chi2']-s['chi2']
                    if dc<12: q['H']=s['H']; s=q
                    else: ok_=False; [getattr(S,a).pop() for a in ('t','o','u','p','q','sp','sq','lab')]
                R.append(dict(pid=x.pid,t=t,filt=x.filtercode,sig=p[5][0],ok=ok_,G=Gx,lim=x.maglimit,dchi2=dc,**m)); print('  dt %.1f %s G %.2f lim %.2f sig %.2f | S/N %.1f mag %.2f off %.2f %.2f chance %.3f dchi2 %.1f %s'%(t-s['t0'],x.filtercode,Gx,x.maglimit,p[5][0],m['sn'],m['mag'],m['dE'],m['dN'],m['chance'],dc,'ACCEPTED' if ok_ else ''),flush=True); pd.DataFrame(R).to_csv(f,index=False)
            if len(S.t)>n0+1: break
    H=s['H']; s,acc=L.grow([sid],verb=False,maxsig=900.,init=(S,s,{sid},[])); print('MPC tracklets',[(a[0],a[1],'%.0f d'%(a[2]-s['t0']),'sig %.0f'%a[5],'x2 %.1f'%a[7]) for a in acc]); r=pd.DataFrame(R); r.to_csv(f,index=False); print('ZTF images',len(r),'accepted',int(r.ok.sum()),L.show(s)); json.dump(dict(id=sid,y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof'],H=H,labels=[str(x) for x in np.concatenate(S.lab)],mpc=[list(map(str,a)) for a in acc]),open(D+f'grow4_{-sid}.json','w')); return s
if __name__=='__main__': run(int(sys.argv[1]),float(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2][0]!='-' else 5.)
