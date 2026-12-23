"""Look for the trail of the near-Earth body in the ZTF difference images: matched filter with the predicted length and direction. Each image: map of S/N along and across the error ellipse.
unk_neoztf2.py ORBIT.json get|run"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,os,json,unk_neopred as P,unk_ztf as Z,unk_neoztf as N; from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates; from scipy.signal import fftconvolve
D=N.D; JD=N.JD; TT=N.TT
def name(x,k='scimrefdiffimg.fits.fz'): fd=f'{int(x.fd):014d}'; return f'{fd[:4]}/{fd[4:8]}/{fd[8:]}/ztf_{fd}_{int(x.field):06d}_{x.filt}_c{int(x.ccd):02d}_o_q{int(x.qid)}_{k}'
def load(x,k='scimrefdiffimg.fits.fz'):
    g=D+'ztf/'+os.path.basename(name(x,k))
    if not os.path.exists(g):
        z=Z.get('https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/'+name(x,k))
        if z is None: return None
        open(g,'wb').write(z.content)
    h=fits.open(g); return h[1] if len(h)>1 else h[0]
def kernel(L,pa_xy,s,n=13):
    y,x=np.mgrid[-n:n+1,-n:n+1].astype(float); K=0; m=max(int(L*4),1)
    for u in (np.linspace(-.5,.5,m) if m>1 else [0]): K=K+np.exp(-((x-u*L*np.cos(pa_xy))**2+(y-u*L*np.sin(pa_xy))**2)/2/s**2)
    return K/K.sum()
def maps(s,x,half=420):
    h=load(x)
    if h is None: return None
    im=h.data.astype(float); w=WCS(h.header); tm=x.jd+x.exp/2/86400-JD+TT; p=N.place(s,np.array([tm-x.exp/2/86400,tm,tm+x.exp/2/86400])); X,Y=w.all_world2pix(np.c_[p[0],p[1]],0).T; L=np.hypot(X[2]-X[0],Y[2]-Y[0]); pa=np.arctan2(Y[2]-Y[0],X[2]-X[0]); x0,y0=int(X[1]),int(Y[1]); ya,xa=max(0,y0-half),max(0,x0-half); c=im[ya:y0+half,xa:x0+half]; bad=~np.isfinite(c)|(c<-1e20); u,cn=np.unique(c[~bad],return_counts=True); flat=u[cn.argmax()] if cn.max()>400 else np.nan; bad|=(c==flat)      # masked areas (bright star halos, edges) hold one constant value
    bg=np.nanmedian(c[~bad]); sd=1.4826*np.nanmedian(np.abs(c[~bad]-bg)); c=np.where(bad,0,c-bg); fw=float(h.header.get('SEEING',2.2)); K=kernel(L,pa,max(fw,1.6)/2.3548); F=fftconvolve(c,K[::-1,::-1],'same')/(K**2).sum(); G=fftconvolve((~bad).astype(float),K[::-1,::-1],'same'); e=sd/np.sqrt((K**2).sum()); S=np.where(G>.9,F/e,np.nan); S=S/(1.4826*np.nanmedian(np.abs(S-np.nanmedian(S)))); return dict(S=S,F=F,c=c,sd=sd,w=w,xa=xa,ya=ya,X=X[1],Y=Y[1],L=L,pa=pa,p=p,tm=tm,zp=float(h.header.get('MAGZP',np.nan)),K=K)
if __name__=='__main__':
    s=P.load(sys.argv[1]); l=pd.read_csv(D+'ztf_list.csv').sort_values('jd').head(8)
    for _,x in l.iterrows():
        m=maps(s,x)
        if m is None: print(x.fd,'no difference image'); continue
        C=m['p'][2][1]; J=np.array([[m['w'].all_world2pix([[m['p'][0][1]+dx/3600/np.cos(np.radians(m['p'][1][1])),m['p'][1][1]+dy/3600]],0)[0]] for dx,dy in ((1,0),(0,1))])[:,0]-[m['X'],m['Y']]; Cp=J.T@C@J; iC=np.linalg.inv(Cp); yy,xx=np.mgrid[:m['S'].shape[0],:m['S'].shape[1]]; dx,dy=xx+m['xa']-m['X'],yy+m['ya']-m['Y']; M=np.sqrt(iC[0,0]*dx**2+2*iC[0,1]*dx*dy+iC[1,1]*dy**2); S=np.where(np.isfinite(m['S']),m['S'],-9); T=S.copy(); print('%.3f %s V %.1f trail %.1f px angle %.0f zp %.2f sd %.1f size %s; noise: pixels > 5 per arcmin2 %.2f'%(x.jd,x.filt,x.V,m['L'],np.degrees(m['pa']),m['zp'],m['sd'],S.shape,(S>5).mean()*3600)); 
        for k in range(6):
            q=np.where(M<4,T,-9); i=np.unravel_index(q.argmax(),q.shape); X,Y=i[1]+m['xa'],i[0]+m['ya']; w_,E=np.linalg.eigh(Cp); v=E.T@np.array([X-m['X'],Y-m['Y']]); a,d=m['w'].all_pix2world([[X,Y]],0)[0]; print('   S/N %.1f mag %.2f along %.1f px (%.2f sig) across %.1f px (%.2f sig) at %.5f %.5f'%(T[i],m['zp']-2.5*np.log10(max(m['F'][i],1e-3)),v[1],v[1]/np.sqrt(w_[1]),v[0],v[0]/np.sqrt(w_[0]),a,d)); T[max(0,i[0]-7):i[0]+8,max(0,i[1]-7):i[1]+8]=-9
