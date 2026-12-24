"""Blind search of public ZTF difference images for the body of a short Gaia track: every orbit allowed by Gaia (grid in distance and radial speed, chi2 of Gaia +12), light summed over all images within W days with the matched filter. unk_ztftrk.py ID W
Statistic: S/N of the sum after the best image is left out (one image cannot fake it), and the full S/N. Null: the same search with every image shifted by its own random 20 to 90 arcsec, 60 times. Injection at the expected brightness gives the chance to see the body. -> ztftrk_ID.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,io,os,requests,time,unk_link as L,unk_orb as U,unk_fit as F; from scipy.interpolate import RectBivariateSpline as RB; from scipy.signal import fftconvolve; from astropy.io import fits; from astropy.wcs import WCS; import warnings; warnings.filterwarnings('ignore')
D='data/solarsystem/unk/'; I=D+'ztfdiff/'; os.makedirs(I,exist_ok=True); JD=2455197.5; TT=69.184/86400; AS=206264.806; S_=requests.Session()
def get(u,**k):
    for a in range(5):
        try:
            r=S_.get(u,timeout=200,**k)
            if r.status_code==200: return r
            if r.status_code==404: return None
        except requests.RequestException: pass
        time.sleep(4*(a+1))
def family(sid,cut=12.):
    g=F.load([sid]); sal=U.salof(g); lo,hi,a,b=.05,6.,-.022,.022
    for it in range(6):
        r=np.geomspace(lo,hi,70); v=np.linspace(a,b,61); d,te,dof=U.fit(g,rho=r,rd=v,sal=sal,sac=.6); c=np.where(np.isfinite(d.chi2),d.chi2,1e6).reshape(70,61); ok=(c-c.min()<cut+25)&((d.e<1)&(d.q>.1)).values.reshape(70,61); i,j=np.where(ok); n=(lo,hi,a,b)
        lo,hi=r[max(i.min()-1,0)],r[min(i.max()+1,69)]; a,b=v[max(j.min()-1,0)],v[min(j.max()+1,60)]
        if np.allclose((lo,hi,a,b),n,rtol=.05): break
    return g,d,r,v,c,te
if __name__=='__main__':
    sid,W=int(sys.argv[1]),float(sys.argv[2]); g,d,r,v,c,te=family(sid); G=g.g_mag.mean(); G=20.45 if not np.isfinite(G) else G; tb=float(L.E.tcb2tdb(np.array([te]))[0]); Y=d[[f'y{k}' for k in range(6)]].values; P0=L.Q.planets(tb); print(sid,'G %.2f rho %.2f to %.2f rd %.4f to %.4f'%(G,r[0],r[-1],v[0],v[-1]),flush=True)
    good=((c-c.min()<37)&((d.e<1)&(d.q>.1)).values.reshape(c.shape)).ravel()
    def place(t):
        o=(L.Q.planets(t)[3]-L.Q.planets(t)[0]+L.Q.topo(['I41'],np.array([t]))[0])[None]; return U.pred(Y,np.array([t]),tb,o)[:,0]
    # images: search along the family once a day
    T=[]
    for t in np.arange(tb-W,tb+W+.01,1.):
        p=place(t)[good]; left=p
        for _ in range(12):
            if not len(left): break
            q=left[0]; left=left[left@q<np.cos(np.radians(.35))]; ra,de=np.degrees(np.arctan2(q[1],q[0]))%360,np.degrees(np.arcsin(q[2])); f=I+f'q_{ra:.3f}_{de:.3f}_{t:.2f}.csv'
            if not os.path.exists(f): x=get('https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci',params=dict(POS=f'{ra:.4f},{de:.4f}',SIZE='0.6',WHERE=f'obsjd>{JD+t-.5} AND obsjd<{JD+t+.5}',ct='csv')); open(f,'w').write(x.text if x else '')
            try: T.append(pd.read_csv(f))
            except Exception: pass
    T=pd.concat(T).drop_duplicates('pid') if T else pd.DataFrame(); T=T[(T.maglimit>19.8)&(T.infobits<2**25)] if len(T) else T; M=[]; print('ZTF images near',len(T),flush=True)
    for x in T.sort_values('obsjd').itertuples():
        t=x.obsjd+x.exptime/2/86400-JD+TT; p=place(t); ra,de=np.degrees(np.arctan2(p[:,1],p[:,0]))%360,np.degrees(np.arcsin(p[:,2])); w=WCS(dict(CTYPE1='RA---TAN',CTYPE2='DEC--TAN',CRPIX1=x.crpix1,CRPIX2=x.crpix2,CRVAL1=x.crval1,CRVAL2=x.crval2,CD1_1=x.cd11,CD1_2=x.cd12,CD2_1=x.cd21,CD2_2=x.cd22)); X,Yy=w.all_world2pix(ra,de,0); ins=(X>0)&(X<3072)&(Yy>0)&(Yy<3080)&good
        if ins.sum()/good.sum()<.05: continue
        fd=f'{int(x.filefracday):014d}'; nm=f'ztf_{fd}_{int(x.field):06d}_{x.filtercode}_c{int(x.ccdid):02d}_o_q{int(x.qid)}_scimrefdiffimg.fits.fz'; f=I+nm
        if not os.path.exists(f):
            z=get(f'https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{fd[:4]}/{fd[4:8]}/{fd[8:]}/{nm}')
            if z is None: continue
            open(f,'wb').write(z.content)
        try: h=fits.open(f)[1]; im=h.data.astype('f4')
        except Exception as e: print('bad',nm,e); continue
        w=WCS(h.header); hd=h.header; zp=hd.get('MAGZP',hd.get('MAGZPDIF',26.)); X,Yy=w.all_world2pix(ra,de,0); bad=~np.isfinite(im)|(im<-1e4); im=np.where(bad,0,im); bk=np.median(im[~bad][::50]); im-=bk
        s=max(x.seeing,1.4)/1.01/2.355; n=int(4*s)+1; yy,xx=np.mgrid[-n:n+1,-n:n+1]; K=np.exp(-(xx**2+yy**2)/2/s**2).astype('f4'); K/=K.sum(); B=192; sd=np.ones_like(im)
        for a in range(0,im.shape[0],B):
            for b in range(0,im.shape[1],B): q=im[a:a+B,b:b+B][~bad[a:a+B,b:b+B]]; sd[a:a+B,b:b+B]=max(1.4826*np.median(np.abs(q-np.median(q))),1e-3) if len(q)>500 else 1e6
        V=np.where(bad,0,1/sd**2); hot=np.abs(im)>8*sd; V=np.where(fftconvolve(hot.astype('f4'),np.ones((5,5),'f4'),'same')>.5,V*.0+V*1e-3*0,V) if hot.mean()>.02 else V; im=np.clip(im,-8*sd,14*sd); A=fftconvolve(im*V,K,'same').astype('f4'); WW=np.maximum(fftconvolve(V,K**2,'same'),0).astype('f4'); z=A/np.sqrt(np.maximum(WW,1e-12)); sc=1.4826*np.median(np.abs(z[::7,::7][WW[::7,::7]>0])); A/=sc; WW=WW; col={'zg':.35,'zr':-.1,'zi':-.3}[x.filtercode]; Fe=10**(-.4*(G+col-zp)); A=A*1.; WW=WW   # A in units so that A/sqrt(W) has unit scatter
        M.append(dict(t=t,f=x.filtercode,A=A,W=WW,Fe=Fe/sc,X=X.reshape(c.shape),Y=Yy.reshape(c.shape),lim=x.maglimit,exp=Fe/sc*np.sqrt(np.median(WW[::9,::9])),zp=zp)); print('  %.3f %s limit %.2f family inside %.2f expected S/N of the body %.1f'%(t-tb,x.filtercode,x.maglimit,ins.sum()/good.sum(),M[-1]['exp']),flush=True)
    if len(M)<2: print('too few images'); sys.exit()
    # fine grid: steps below one pixel in every image
    lr=np.log(r); gx=max(np.nanmax(np.abs(np.gradient(m['X'],lr,axis=0))[good.reshape(c.shape)]) for m in M),max(np.nanmax(np.abs(np.gradient(m['Y'],lr,axis=0))[good.reshape(c.shape)]) for m in M); gv=max(np.nanmax(np.abs(np.gradient(m['X'],v,axis=1))[good.reshape(c.shape)]) for m in M),max(np.nanmax(np.abs(np.gradient(m['Y'],v,axis=1))[good.reshape(c.shape)]) for m in M); n1=int(np.hypot(*gx)*(lr[-1]-lr[0])/1.2)+2; n2=int(np.hypot(*gv)*(v[-1]-v[0])/1.2)+2; print('grid',n1,n2,flush=True)
    if n1*n2>4e8: print('too large'); sys.exit()
    cs=RB(lr,v,np.minimum(c-c.min(),500),kx=1,ky=1); gd=RB(lr,v,good.reshape(c.shape).astype(float),kx=1,ky=1); LR,V_=[],[]
    for a in np.array_split(np.linspace(lr[0],lr[-1],n1),max(1,n1//200)): q=cs(a,np.linspace(v[0],v[-1],n2)); ok=(q<12)&(gd(a,np.linspace(v[0],v[-1],n2))>.3); i,j=np.where(ok); LR.append(a[i]); V_.append(np.linspace(v[0],v[-1],n2)[j])
    LR,V_=np.concatenate(LR),np.concatenate(V_); print('paths',len(LR),flush=True)
    if len(LR)>1.5e7: print('too many paths'); sys.exit()
    for m in M: m['x']=RB(lr,v,m['X'])(LR,V_,grid=False).astype('f4'); m['y']=RB(lr,v,m['Y'])(LR,V_,grid=False).astype('f4'); del m['X'],m['Y']
    def run(off):
        a=np.zeros(len(LR),'f4'); w=a.copy(); bs=np.full(len(LR),-9,'f4'); ba=a.copy(); bw=a.copy(); n=np.zeros(len(LR),'i2')
        for m,o in zip(M,off):
            ix=np.rint(m['x']+o[0]).astype(int); iy=np.rint(m['y']+o[1]).astype(int); ny,nx=m['A'].shape; q=(ix>=0)&(iy>=0)&(ix<nx)&(iy<ny); A=np.zeros(len(LR),'f4'); Wq=A.copy(); A[q]=m['A'][iy[q],ix[q]]*m['Fe']; Wq[q]=m['W'][iy[q],ix[q]]*m['Fe']**2; s=A/np.sqrt(np.maximum(Wq,1e-12)); u=s>bs; bs=np.where(u,s,bs); ba=np.where(u,A,ba); bw=np.where(u,Wq,bw); a+=A; w+=Wq; n+=Wq>0
        return np.where(n>=2,(a-ba)/np.sqrt(np.maximum(w-bw,1e-9)),0),a/np.sqrt(np.maximum(w,1e-9)),a/np.maximum(w,1e-9),n
    z0=np.zeros((len(M),2)); L1,S,fl,n=run(z0); rng=np.random.default_rng(3); N1=[];NS=[]
    for _ in range(60): th=rng.uniform(0,2*np.pi,len(M)); rr=rng.uniform(20,90,len(M)); q=run(np.c_[rr*np.cos(th),rr*np.sin(th)]); N1.append(q[0].max()); NS.append(q[1].max())
    j=L1.argmax(); k=S.argmax(); print('BEST without best image %.1f (all %.1f, light over prediction %.2f, images %d) | best sum %.1f (without best %.1f) | null 95%% and max: %.1f %.1f, sum %.1f %.1f'%(L1[j],S[j],fl[j],n[j],S[k],L1[k],np.quantile(N1,.95),max(N1),np.quantile(NS,.95),max(NS)),flush=True); full=np.sqrt(sum(m['exp']**2 for m in M)); print('expected sum S/N of the body %.1f'%full); R=[]
    for h in {j,k}:
        i=np.hypot(d.rho-np.exp(LR[h]),0).argmin(); e=U.fit(g,rho=np.array([np.exp(LR[h])]),rd=np.array([V_[h]]),sal=U.salof(g),sac=.6)[0].iloc[0]; per=[(round(m['t']-tb,2),m['f'],round(float(m['A'][min(max(int(round(m['y'][h])),0),m['A'].shape[0]-1),min(max(int(round(m['x'][h])),0),m['A'].shape[1]-1)]/np.sqrt(max(m['W'][min(max(int(round(m['y'][h])),0),m['A'].shape[0]-1),min(max(int(round(m['x'][h])),0),m['A'].shape[1]-1)],1e-9))),1)) for m in M]; print('  orbit rho %.4f rd %.5f a %.3f e %.3f i %.2f q %.2f dchi2 %.1f'%(e.rho,e.rd,e.a,e.e,e.i,e.q,e.chi2-c.min()),per); R.append(dict(L1=float(L1[h]),S=float(S[h]),y=[float(e[f'y{q}']) for q in range(6)],a=e.a,e=e.e,i=e.i,q=e.q))
    json.dump(dict(id=sid,tb=tb,te=te,N1=[float(q) for q in N1],NS=[float(q) for q in NS],best=R),open(D+f'ztftrk_{-sid}.json','w'))
