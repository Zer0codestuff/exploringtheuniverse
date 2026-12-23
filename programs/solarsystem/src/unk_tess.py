"""Search for the near-Earth track -4157684062 in TESS full frame images along every orbit the Gaia track allows. unk_tess.py prep | run DAYS [dx dy (deg, null)] [inj T]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,glob,os,requests,re,warnings; from scipy.interpolate import CubicSpline as CS,RectBivariateSpline; from scipy.ndimage import gaussian_filter; warnings.filterwarnings('ignore'); D='data/solarsystem/unk/neo/'; I_=-4157684062; JD=2455197.5
FN=os.environ.get('FINE','fine.npz')
def control(g):
    'positive control: places of 2008 HS3 (JPL orbit, hs3.json) at the epochs, scan angles and errors of the real track'
    import json,unk_link as L,ephem as E; q=json.load(open(D+'hs3.json')); g=g.copy(); t=E.tcb2tdb(g.epoch.values); c,_,r=L.predict(dict(y=np.array(q['y']),t0=q['t0']),t,g[['x_gaia','y_gaia','z_gaia']].values/E.K); rng=np.random.default_rng(11); tr=np.floor(g.epoch.values*50).astype(int); e={k:rng.normal(size=2) for k in np.unique(tr)}; P=np.radians(g.position_angle_scan.values); al=np.array([e[k][0] for k in tr])*.0003+rng.normal(size=len(g))*.0005; ac=np.array([e[k][1] for k in tr])*.4; d=np.arcsin(c[:,2]); g['ra']=np.degrees(np.arctan2(c[:,1],c[:,0]))%360+(al*np.sin(P)-ac*np.cos(P))/3600/np.cos(d); g['dec']=np.degrees(d)+(al*np.cos(P)+ac*np.sin(P))/3600; print('control: true distance from Gaia',r[:1]); return g
def bary(h):
    'time at the spacecraft: the header times carry the barycentric correction of the field'
    import re; return float(re.search(r'BARYCORR=\s*([-+0-9.Ee]+)',str(h['hdr'])).group(1))
def prep():
    import unk_orb as U,response as Q,ephem as E
    o=pd.read_parquet('data/solarsystem/unk/type5.parquet'); g=o[o.source_id==I_]; g=control(g) if FN!='fine.npz' else g; ro=np.geomspace(.012,.30,110); sl=np.full(len(g.dropna(subset=['ra'])),.012); K=np.linspace(-4.5,4.5,13); A=[];r0=[];sg=[]; c0=None
    for r in ro:                                       # valley of chi2 in the radial speed for every distance: centre and width, then 13 orbits across it
        lo,hi=(-.02,.006) if c0 is None else (c0-.0012,c0+.0012)
        for it in range(4):
            x=np.linspace(lo,hi,15); d,t0,_=U.fit(g,rho=np.array([r]),rd=x,sal=sl,sac=.6); d=d[np.isfinite(d.chi2)]; j=d.chi2.values.argmin(); q=np.polyfit(d.rd.values[max(j-2,0):j+3]-d.rd.values[j],d.chi2.values[max(j-2,0):j+3],2); c0=d.rd.values[j]-q[1]/2/q[0]; w=1/np.sqrt(max(q[0],1.)); lo,hi=c0-6*w,c0+6*w
        d,t0,_=U.fit(g,rho=np.array([r]),rd=c0+K*w,sal=sl,sac=.6); A.append(d[[f'y{k}' for k in range(6)]+['chi2']].values); r0.append(c0); sg.append(w)
    A=np.array(A); tb=float(E.tcb2tdb(np.array([t0]))[0]); P=Q.planets(tb); V=(Q.planets(tb+.5)[0]-Q.planets(tb-.5)[0]); lr=np.log(ro); f=lambda k:RectBivariateSpline(lr,K,A[:,:,k],kx=3,ky=3); cm=A[:,6,6]; print('least chi2 along the valley',cm[::12].round(1),'at the edges of 4.5 widths',(A[:,0,6]-cm)[::24].round(1)); ev=lambda l,r:np.interp(l,lr,cm)+np.asarray(r)**2; LR=np.linspace(lr[0],lr[-1],5000); RK=np.linspace(-4,4,61); L,R=np.meshgrid(LR,RK,indexing='ij'); L,R=L.ravel(),R.ravel(); c=ev(L,R); m=c.min(); w=c<m+16; L,R=L[w],R[w]; Y=np.stack([f(k).ev(L,R) for k in range(6)],1); print('valley: rho, rd, width',[(round(float(x),3),round(float(y),5),round(float(z),6)) for x,y,z in list(zip(ro,r0,sg))[::18]])
    e=U.elem(Y); ok=(e.e<.98)&(e.q>.3); Y=Y[ok]+np.r_[P[0],V]; L,R=L[ok],R[ok]; print('fine orbits',len(Y),'best chi2',m)
    T=tb+np.arange(-1,9.01,.5); X=[]
    for a in range(0,len(Y),20000): X.append(Q.prop(tb,Y[a:a+20000],np.zeros((len(Y[a:a+20000]),3)),T).astype('f8')[:,:,:3])
    X=np.concatenate(X,1); t=np.arange(tb-1.2,tb+9.21,.1); s=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND="'-95'",OBJ_DATA="'NO'",EPHEM_TYPE="'VECTORS'",CENTER="'500@0'",START_TIME=f"'JD{t[0]+JD:.5f}'",STOP_TIME=f"'JD{t[-1]+JD+.05:.5f}'",STEP_SIZE="'144 min'",TIME_TYPE="'TDB'",REF_PLANE="'FRAME'",OUT_UNITS="'AU-D'",VEC_TABLE="'1'",CSV_FORMAT="'YES'"),timeout=120).text; tp=np.array([[float(x) for x in l.split(',')[2:5]] for l in s.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]); assert len(tp)>=len(t),len(tp); tp=tp[:len(t)]; np.savez(D+FN,T=T,X=X,tb=tb,lr=L,rd=R,tt=t,tp=tp,chi=ev(L,R)-m,e=e.e[ok],q=e.q[ok],a=e.a[ok],i=e.i[ok]); print('saved')
def sky(z,t):                                              # direction from TESS with light time (one step), degrees
    p=CS(z['tt'],z['tp'])(t); X=CS_X(t); d=np.linalg.norm(X-p,axis=1); X=X-(d/173.1446)[:,None]*(CS_X(t+.01)-CS_X(t-.01))/.02; u=X-p; r=np.linalg.norm(u,axis=1); u/=r[:,None]
    v=(CS(z['tt'],z['tp'])(t+.05)-CS(z['tt'],z['tp'])(t-.05))/.1/173.1446; u=u+v; u/=np.linalg.norm(u,axis=1)[:,None]; return np.degrees(np.arctan2(u[:,1],u[:,0]))%360,np.degrees(np.arcsin(u[:,2])),r          # TESS WCS follows stars of the images: aberration of 20 arcsec is common to star and body, removed below
def run(days,off=(0.,0.),inj=None):
    global CS_X
    from astropy.wcs import WCS; from astropy.io import fits
    z=dict(np.load(D+FN)); CS_X=CS(z['T'],z['X'],axis=0); n=z['X'].shape[1]; S=np.zeros(n); W=np.zeros(n); N=np.zeros(n,int); half=[np.zeros((2,n)) for _ in range(2)]; rng=np.random.default_rng(3); jin=rng.integers(n) if inj else None; TB=z['tb']
    for c in (1,2,3):
        F=sorted(glob.glob(D+f'tess/tess*-2-{c}-*.npz')); M=[]
        for f in F:
            h=np.load(f); tm=(float(h['t0'])+float(h['t1']))/2+2457000-JD-bary(h)
            if days[0]<=tm-TB<days[1] and int(h['q'])==0: M.append((tm,f))
        if len(M)<20: print('ccd',c,'only',len(M)); continue
        M.sort(); wc=WCS(fits.Header.fromstring(str(np.load(M[len(M)//2][1])['hdr']))); g=np.arange(20,2040,60.); gx,gy=np.meshgrid(g,g); a,d=wc.all_pix2world(gx.ravel()+44,gy.ravel(),0); a0,d0=wc.all_pix2world(1068,1024,0); 
        def tan(a,d): a,d=np.radians(a-a0),np.radians(d); s0,c0=np.sin(np.radians(d0)),np.cos(np.radians(d0)); q=s0*np.sin(d)+c0*np.cos(d)*np.cos(a); return np.cos(d)*np.sin(a)/q*10,(c0*np.sin(d)-s0*np.cos(d)*np.cos(a))/q*10,q
        def bas(x,y): return np.stack([x**i*y**j for i in range(6) for j in range(6-i)],-1)
        X,Y,_=tan(a,d); cx=np.linalg.lstsq(bas(X,Y),gx.ravel(),rcond=None)[0]; cy=np.linalg.lstsq(bas(X,Y),gy.ravel(),rcond=None)[0]; print('ccd',c,len(M),'images; plate fit rms px %.3f'%np.std(bas(X,Y)@cx-gx.ravel()),flush=True)
        # two-pass: positions first (memory), images in blocks of 48 (one day) with their own reference
        for b in range(0,len(M),48):
            B=M[b:b+48]
            if len(B)<16: B=M[-48:] ; 
            C=np.stack([np.load(f)['d'] for _,f in B]); 
            Pp=[]
            for tm,f in B:
                a,d,r=sky(z,tm); v=(CS(z['tt'],z['tp'])(tm+.05)-CS(z['tt'],z['tp'])(tm-.05))/.1/173.1446; ar,dr=np.radians(a),np.radians(d); u=np.stack([np.cos(dr)*np.cos(ar),np.cos(dr)*np.sin(ar),np.sin(dr)],1)-v; u/=np.linalg.norm(u,axis=1)[:,None]; a,d=np.degrees(np.arctan2(u[:,1],u[:,0]))%360,np.degrees(np.arcsin(u[:,2])); a=a+off[0]/np.cos(np.radians(d)); d=d+off[1]; x,y,q=tan(a,d); g_=(q>.95)&(abs(x)<2.2)&(abs(y)<2.2); px=np.full(n,-9.); py=np.full(n,-9.); A=bas(x[g_],y[g_]); px[g_]=A@cx; py[g_]=A@cy; Pp.append((px,py))
            if inj:                                         # synthetic body: flux of magnitude T spread over a Gaussian of 0.9 px, along the trail of 30 min
                for k in range(len(B)):
                    x0,y0=Pp[k][0][jin],Pp[k][1][jin]
                    if 10<x0<2038 and 10<y0<2038:
                        k2=min(k+1,len(B)-1); k1=max(k-1,0); vx,vy=(Pp[k2][0][jin]-Pp[k1][0][jin])/max(k2-k1,1),(Pp[k2][1][jin]-Pp[k1][1][jin])/max(k2-k1,1); fl=10**(-.4*(inj-20.44)); yy,xx=np.mgrid[int(y0)-6:int(y0)+7,int(x0)-6:int(x0)+7]
                        for s in np.linspace(-.5,.5,11): C[k,yy,xx]+=fl/11/(2*np.pi*.81)*np.exp(-((xx-x0-s*vx)**2+(yy-y0-s*vy)**2)/1.62)
            ref=np.median(C,0); C-=ref; sg=1.4826*np.median(abs(C),0); sg=np.sqrt(sg**2+.3**2+(.01*np.maximum(ref,0))**2); iv=1/sg**2; K=1/(4*np.pi*1.1**2)
            den=gaussian_filter(iv,1.1/np.sqrt(2))*K                      # sum of psf^2/var
            for k,(tm,f) in enumerate(B):
                im=np.clip(C[k],-8*sg,8*sg); sc=np.median(abs(im/sg))*1.4826; num=gaussian_filter(im*iv,1.1); px,py=Pp[k]; w=(px>8)&(px<2039)&(py>8)&(py<2039); ix,iy=np.rint(px[w]).astype(int),np.rint(py[w]).astype(int); wt=1/max(sc,1)**2; S[w]+=num[iy,ix]*wt; W[w]+=den[iy,ix]*wt; N[w]+=1; h=int((tm*48)%2); half[0][h][w]+=num[iy,ix]*wt; half[1][h][w]+=den[iy,ix]*wt
            del C
    sn=S/np.sqrt(np.maximum(W,1e-9)); sn[N<30]=0; sd=1.4826*np.median(abs(sn[N>=30]-np.median(sn[N>=30]))); o=np.argsort(-sn); fl=S/np.maximum(W,1e-9); H=half[0]/np.sqrt(np.maximum(half[1],1e-9)); out=[]
    for j in o:
        if len(out)>=6: break
        if all(abs(z['lr'][j]-z['lr'][i])>.01 or abs(z['rd'][j]-z['rd'][i])>1e-4 for i in out): out.append(j)
    print('days',days,'offset',off,'injected',inj,'| orbits covered %.3f'%np.mean(N>=30),'scatter of S/N %.2f'%sd,'max %.2f min %.2f'%(sn.max(),sn.min())); 
    if inj: j=jin; print('  injected orbit: S/N %.1f, magnitude %.2f, images %d, rho %.4f'%(sn[j],20.44-2.5*np.log10(max(fl[j],1e-3)),N[j],np.exp(z['lr'][j])))
    for j in out: print('  S/N %.1f halves %.1f %.1f  T %.2f  n %d  rho %.4f rd %.5f dchi2 %.1f  a %.2f e %.2f i %.1f q %.3f'%(sn[j],H[0][j],H[1][j],20.44-2.5*np.log10(max(fl[j],1e-3)),N[j],np.exp(z['lr'][j]),z['rd'][j],z['chi'][j],z['a'][j],z['e'][j],z['i'][j],z['q'][j]))
if __name__=='__main__':
    if sys.argv[1]=='prep': prep()
    else: v=sys.argv; days=tuple(map(float,v[2].split(','))); off=tuple(map(float,v[3].split(','))) if len(v)>3 else (0.,0.); run(days,off,float(v[4]) if len(v)>4 else None)
