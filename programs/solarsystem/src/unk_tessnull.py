"""Blind search of TESS with all 220,761 orbits, true and null versions in one pass. Nulls: the family moved on the sky (24 offsets across and beyond its line), the frames paired with places of other hours (cyclic), and the images of the week before with the places of the search days.
unk_tessnull.py A | B      A: images of 3 to 6 April; B: images of 27 to 30 March with the places of 3 to 6 April"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,glob,json,unk_tess as U,unk_tess2 as T2; from scipy.interpolate import CubicSpline as CS; from scipy.ndimage import gaussian_filter; from astropy.wcs import WCS; from astropy.io import fits; D=U.D; mode=sys.argv[1]; D0,D1=-.2,3.9
z=dict(np.load(D+U.FN)); U.CS_X=CS(z['T'],z['X'],axis=0); n=z['X'].shape[1]; TB=float(z['tb']); 
# direction of the line of the family on the sky near its best part: about (0.86, 0.51); nulls go across it by 0.3 to 1.6 deg, and along plus across
al=np.array([.86,.51]); ac=np.array([-.51,.86]); V=[('true',0.,0.,0)]+[('moved',*(a*al+c*ac),0) for c in (.3,-.3,.5,-.5,.75,-.75,1.,-1.,1.3,-1.3,1.6,-1.6) for a in (0.,1.5)]+[('hours',0.,0.,k) for k in (12,24,36,-12,-24,-36)] if mode=='A' else [('true',0.,0.,0)] if mode=='C' else [('week before',0.,0.,0)]+[('week before moved',*(c*ac),0) for c in (.4,-.4,.8,-.8,1.2,-1.2)]
S=np.zeros((len(V),n),'f4'); W=np.zeros((len(V),n),'f4'); N=np.zeros((len(V),n),'i2'); H=np.zeros((2,2,n),'f4')
def tan_(wc):
    a0,d0=map(float,wc.all_pix2world(1068,1024,0)); s0,c0=np.sin(np.radians(d0)),np.cos(np.radians(d0))
    def f(a,d): a,d=np.radians(a-a0),np.radians(d); q=s0*np.sin(d)+c0*np.cos(d)*np.cos(a); return np.cos(d)*np.sin(a)/q*10,(c0*np.sin(d)-s0*np.cos(d)*np.cos(a))/q*10,q
    return f
bas=lambda x,y:np.stack([x**i*y**j for i in range(6) for j in range(6-i)],-1)
sp=CS(z['tt'],z['tp'])
def sky(t): a,d,r=U.sky(z,t); v=(sp(t+.05)-sp(t-.05))/.1/173.1446; ar,dr=np.radians(a),np.radians(d); u=np.stack([np.cos(dr)*np.cos(ar),np.cos(dr)*np.sin(ar),np.sin(dr)],1)-v; u/=np.linalg.norm(u,axis=1)[:,None]; return np.degrees(np.arctan2(u[:,1],u[:,0]))%360,np.degrees(np.arcsin(u[:,2]))
sh=0. if mode in 'AC' else float(sys.argv[2]) if len(sys.argv)>2 else -7.                      # B: image at day t - 7 gets the place of day t
for c in (1,2,3):
    M=[]
    for f in sorted(glob.glob(D+f'tess/tess*-2-{c}-*.npz')):
        tm,ql=T2.when(f)
        if D0<=tm-TB-sh<D1 and ql==0: M.append((tm-sh,f))
    if len(M)<20: print('ccd',c,len(M)); continue
    M.sort(); wc=WCS(fits.Header.fromstring(str(np.load(M[len(M)//2][1])['hdr']))); g=np.arange(20,2040,60.); gx,gy=np.meshgrid(g,g); tan=tan_(wc); X,Y,_=tan(*wc.all_pix2world(gx.ravel()+44,gy.ravel(),0)); cx=np.linalg.lstsq(bas(X,Y),gx.ravel(),rcond=None)[0]; cy=np.linalg.lstsq(bas(X,Y),gy.ravel(),rcond=None)[0]; tt=np.array([m[0] for m in M])
    for b in range(0,len(M),48):
        i0=np.arange(b,min(b+48,len(M))); i=i0 if len(i0)>=16 else np.arange(max(0,len(M)-48),len(M)); C=np.stack([np.load(M[k][1])['d'] for k in i]); ref=np.median(C,0); C-=ref; sg=1.4826*np.median(abs(C),0); y1,x1=np.gradient(ref); sg=np.sqrt(sg**2+.3**2+(.01*np.maximum(ref,0))**2+(.02*np.hypot(x1,y1))**2); sg[ref>80]=1e3; iv=1/sg**2; den=gaussian_filter(iv,1.1/np.sqrt(2))/(4*np.pi*1.21)
        for p,k in enumerate(i):
            if k<b: continue
            im=np.clip(C[p],-8*sg,8*sg); sc=max(np.median(abs(im/sg))*1.4826,1)**2; num=gaussian_filter(im*iv,1.1); cur=None
            for j,(nm,dx,dy,hs) in enumerate(V):
                kk=(k+hs)%len(M); 
                if cur is None or cur[0]!=kk: cur=(kk,*sky(tt[kk]))
                d=cur[2]+dy; a=cur[1]+dx/np.cos(np.radians(d)); x,y,q=tan(a,d); w=np.where((q>.95)&(abs(x)<2.2)&(abs(y)<2.2))[0]; B=bas(x[w],y[w]); px,py=B@cx,B@cy; o=(px>8)&(px<2039)&(py>8)&(py<2039); w=w[o]; ix,iy=np.rint(px[o]).astype(int),np.rint(py[o]).astype(int); S[j,w]+=num[iy,ix]/sc; W[j,w]+=den[iy,ix]/sc; N[j,w]+=1
                if j==0: h=k%2; H[h,0,w]+=num[iy,ix]/sc; H[h,1,w]+=den[iy,ix]/sc
        del C; print('ccd',c,'block',b,flush=True)
R=[]
for j,v in enumerate(V):
    s=S[j]/np.sqrt(np.maximum(W[j],1e-9)); s[N[j]<30]=0; m=s.argmax(); R.append(dict(kind=v[0],dx=round(float(v[1]),3),dy=round(float(v[2]),3),frames=v[3],covered=float((N[j]>=30).mean()),sd=float(1.4826*np.median(abs(s[N[j]>=30]-np.median(s[N[j]>=30])))) if (N[j]>=30).any() else 0,max=float(s[m]),min=float(s.min()),n=int(N[j][m]),rho=float(np.exp(z['lr'][m])),k=float(z['rd'][m]),T=float(20.44-2.5*np.log10(max(S[j][m]/max(W[j][m],1e-9),1e-3))))); print({a:(round(b,3) if isinstance(b,float) else b) for a,b in R[-1].items()})
if mode=='A': s=S[0]/np.sqrt(np.maximum(W[0],1e-9)); np.savez_compressed(D+'blind_true.npz',sn=np.where(N[0]>=30,s,np.nan).astype('f4'),h1=(H[0,0]/np.sqrt(np.maximum(H[0,1],1e-9))),h2=(H[1,0]/np.sqrt(np.maximum(H[1,1],1e-9))))
json.dump(R,open(D+f'blind_{mode}.json','w'))
