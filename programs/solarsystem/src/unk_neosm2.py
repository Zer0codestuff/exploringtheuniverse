"""SkyMapper: is the source the body or faint stars? Flux of the body (trail at the place of the orbit WITHOUT SkyMapper) fitted together with all Gaia stars nearby at their fixed places; same model on other nights at the same sky place (null). unk_neosm2.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,io,os,unk_neopred as P,unk_neoztf as N,unk_link as L; from astropy.io import fits; from astropy.wcs import WCS; from gdr4.tap import tap; from scipy.optimize import nnls
D=N.D+'arch/'; h=pd.read_csv(D+'sm_hits.csv'); s=P.load(sys.argv[1]); h=h[h.band.isin(['g','r','i'])]; c=h.iloc[1]; G=tap(f"select ra,dec,pmra,pmdec,phot_g_mean_mag as g,ref_epoch from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{c.ra:.4f},{c.dec:.4f},0.03))"); 
def img(i):
    g=D+f'smimg_{i}.fits'
    if not os.path.exists(g): r=requests.get('https://api.skymapper.nci.org.au/public/siap/dr4/get_image',params=dict(image=i,format='fits',pos=f'{c.ra:.5f},{c.dec:.5f}',size='0.05,0.05'),timeout=120); open(g,'wb').write(r.content)
    f=fits.open(g); return f[0] if f[0].data is not None else f[1]
def fit(i,mjd,a,d,v,label,free=False):
    f=img(i); im=f.data.astype(float); w=WCS(f.header); dt=(mjd-51544.5)/365.25+2000-G.ref_epoch; k=G.pmra.notna(); X,Y=w.all_world2pix(np.c_[G.ra+np.where(k,G.pmra*dt,0)/3.6e6/np.cos(np.radians(G.dec)),G.dec+np.where(k,G.pmdec*dt,0)/3.6e6],0).T; b=np.nanmedian(im); sd=1.4826*np.nanmedian(abs(im-b)); q=[]
    for x,y,g in zip(X,Y,G.g):       # seeing and small shift of the image from bright single stars
        if 14<g<18 and 15<x<im.shape[1]-15 and 15<y<im.shape[0]-15 and np.sort(np.hypot(X-x,Y-y))[1]>9:
            yy,xx=np.mgrid[int(y)-7:int(y)+8,int(x)-7:int(x)+8]; p=im[int(y)-7:int(y)+8,int(x)-7:int(x)+8]-b
            if np.isfinite(p).all() and p.max()<4e4: S=p.sum(); mx,my=(p*xx).sum()/S,(p*yy).sum()/S; q.append((mx-x,my-y,np.sqrt(((p*((xx-mx)**2+(yy-my)**2)).sum()/S)/2),2.5*np.log10(S)+g))
    q=np.array(q); 
    if len(q)<5: return None
    ox,oy,fw,zp=np.median(q,0); bx,by=w.all_world2pix([[a,d]],0)[0]; r=13; ix,iy=int(round(bx)),int(round(by)); yy,xx=np.mgrid[iy-r:iy+r+1,ix-r:ix+r+1]; p=im[iy-r:iy+r+1,ix-r:ix+r+1]-b
    if p.shape!=(27,27) or not np.isfinite(p).all(): return None
    best=None
    for fs in np.arange(.75,1.16,.05)*fw:
        psf=lambda x,y:np.exp(-((xx-x)**2+(yy-y)**2)/2/fs**2)/(2*np.pi*fs**2); near=np.hypot(X-bx,Y-by)<r+5; St=[psf(x+ox,y+oy) for x,y in zip(X[near],Y[near])]; B0=np.mean([psf(bx+ox+k*v[0],by+oy+k*v[1]) for k in np.linspace(-.5,.5,9)],0); one=np.ones_like(p); A0=np.stack([z.ravel() for z in St+[one,-one]],1); A1=np.c_[A0,B0.ravel()]; x0,r0=nnls(A0,p.ravel()); x1,r1=nnls(A1,p.ravel()); 
        if best is None or r1<best[1]: best=(x1,r1,r0,fs)
    x1,r1,r0,fs=best; C=np.linalg.pinv(A1.T@A1)*sd**2; e=np.sqrt(C[-1,-1]); print('%-22s sigma px %.2f  body flux %.0f +- %.0f (S/N %.1f, mag_G %.2f), chi2 without %.0f with %.0f of %d; nearest stars px %s'%(label,fs,x1[-1],e,x1[-1]/e,zp-2.5*np.log10(max(x1[-1],1)),(r0/sd)**2,(r1/sd)**2,p.size,np.sort(np.hypot(X-bx,Y-by))[:3].round(1)),flush=True); return x1[-1]/e
def surface(i,mjd,a,d,v,g):      # chi2 gain of a body at offsets g (arcsec, east and north) of the place, stars free at fixed places
    f=img(i); im=f.data.astype(float); w=WCS(f.header); dt=(mjd-51544.5)/365.25+2000-G.ref_epoch; k=G.pmra.notna(); X,Y=w.all_world2pix(np.c_[G.ra+np.where(k,G.pmra*dt,0)/3.6e6/np.cos(np.radians(G.dec)),G.dec+np.where(k,G.pmdec*dt,0)/3.6e6],0).T; b=np.nanmedian(im); sd=1.4826*np.nanmedian(abs(im-b)); q=[]
    for x,y,m in zip(X,Y,G.g):
        if 14<m<18 and 15<x<im.shape[1]-15 and 15<y<im.shape[0]-15 and np.sort(np.hypot(X-x,Y-y))[1]>9:
            yy,xx=np.mgrid[int(y)-7:int(y)+8,int(x)-7:int(x)+8]; p=im[int(y)-7:int(y)+8,int(x)-7:int(x)+8]-b
            if np.isfinite(p).all() and p.max()<4e4: q.append((x,y,m,p,xx,yy))
    from scipy.optimize import least_squares
    R=[]
    for x,y,m,p,xx,yy in q: z=least_squares(lambda t:(t[3]*np.exp(-((xx-x-t[0])**2+(yy-y-t[1])**2)/2/t[2]**2)+t[4]-p).ravel(),[0,0,2.2,p.max(),0]).x; R.append((z[0],z[1],abs(z[2]),2.5*np.log10(max(z[3]*2*np.pi*z[2]**2,1))+m))
    ox,oy,fs,zp=np.median(R,0); bx,by=w.all_world2pix([[a,d]],0)[0]; r=22; ix,iy=int(round(bx)),int(round(by)); yy,xx=np.mgrid[iy-r:iy+r+1,ix-r:ix+r+1]; p=im[iy-r:iy+r+1,ix-r:ix+r+1]-b; psf=lambda x,y:np.exp(-((xx-x)**2+(yy-y)**2)/2/fs**2)/(2*np.pi*fs**2); near=np.hypot(X-bx,Y-by)<2*r; one=np.ones_like(p); A0=np.stack([psf(x+ox,y+oy).ravel() for x,y in zip(X[near],Y[near])]+[one.ravel(),-one.ravel()],1); x0,r0=nnls(A0,p.ravel()); act=x0>0; Q_,_=np.linalg.qr(A0[:,act]) ; res=p.ravel()-Q_@(Q_.T@p.ravel()); out=np.zeros((len(g),2)); J=w.all_world2pix([[a+1/3600/np.cos(np.radians(d)),d],[a,d+1/3600]],0)-[bx,by]
    for n,(e,nn) in enumerate(g): cx,cy=[bx,by]+e*J[0]+nn*J[1]; B=np.mean([psf(cx+ox+k_*v[0],cy+oy+k_*v[1]) for k_ in np.linspace(-.5,.5,7)],0).ravel(); B=B-Q_@(Q_.T@B); den=B@B; out[n]=(B@res)/sd**2,den/sd**2
    return out,zp,fs,len(R)
if __name__=='__main__':
    ax=np.arange(-6,6.01,.2); g=np.array([(e,n) for e in ax for n in ax]); tot=np.zeros((len(g),2)); Z=[]
    def night(x,z,p,V): return surface(z.unique_image_id,z.mjd_obs,p[0][1],p[1][1],V[2]-V[0],g)
    keep=[]; print('body and stars, common offset')
    for _,x in h.iterrows():
        p=N.place(s,np.array([x.t-50/86400,x.t,x.t+50/86400]),st='Q55'); V=WCS(img(x.unique_image_id).header).all_world2pix(np.c_[p[0],p[1]],0); o,zp,fs,n=night(x,x,p,V); sn=o[:,0]/np.sqrt(o[:,1]); j=sn.argmax(); col=10**(-.4*(19.3-zp)); tot+=np.c_[o[:,0]*col,o[:,1]*col**2]; keep.append((o,zp,col)); print('  %s psf sigma px %.2f (%d stars): best S/N %.1f at %.1f E %.1f N, mag_G %.2f; at the place S/N %.1f'%(x.band,fs,n,sn[j],*g[j],zp-2.5*np.log10(o[j,0]/o[j,1]),sn[len(g)//2]))
        q=pd.read_csv(io.StringIO(requests.get('https://api.skymapper.nci.org.au/public/siap/dr4/query',params=dict(POS=f'{p[0][1]:.5f},{p[1][1]:.5f}',SIZE='0.01',BAND=x.band,FORMAT='image/fits',INTERSECT='COVERS',RESPONSEFORMAT='CSV'),timeout=100).text)); print('     other nights in',x.band,len(q),end=': '); q=q[(q.exptime>=30)&(abs(q.mjd_obs-x.mjd_obs)>.5)]
        for _,z in q.head(8).iterrows():
            try: oz,zz,fz,_=night(x,z,p,V); sz=oz[:,0]/np.sqrt(np.maximum(oz[:,1],1e-12)); Z.append((x.band,z.mjd_obs,sz.max(),sz[len(g)//2])); print('%.1f'%sz.max(),end=' ')
            except Exception as e: print('x',end=' ')
        print()
    T=tot[:,0]/np.sqrt(tot[:,1]); j=T.argmax(); f=tot[j,0]/tot[j,1]; print('three images together: S/N %.1f at %.1f E %.1f N; G %.2f; per image'%(T[j],*g[j],19.3-2.5*np.log10(f)),[(round(float(o[j,0]/np.sqrt(o[j,1])),1),round(float(zp-2.5*np.log10(max(o[j,0]/o[j,1],1))),2)) for o,zp,_ in keep]); k=T**2>T[j]**2-1; print('   1 sigma range E',g[k][:,0].min().round(1),g[k][:,0].max().round(1),'N',g[k][:,1].min().round(1),g[k][:,1].max().round(1)); k=T**2>T[j]**2-9; print('   3 sigma range E',g[k][:,0].min().round(1),g[k][:,0].max().round(1),'N',g[k][:,1].min().round(1),g[k][:,1].max().round(1))
    P_=[]
    for (_,x),(o,zp,_c) in zip(h.iterrows(),keep):
        p=N.place(s,np.array([x.t]),st='Q55'); q=o[:,0]/np.sqrt(o[:,1]); j=q.argmax(); d=p[1][0]+g[j][1]/3600; P_.append(dict(t=x.t,mjd=x.mjd_obs+50/86400,band=x.band,ra=p[0][0]+g[j][0]/3600/np.cos(np.radians(d)),dec=d,ex=.35,ey=.35,sn=q[j],mag_G=zp-2.5*np.log10(o[j,0]/o[j,1]),image=x.unique_image_id))
    pd.DataFrame(P_).to_csv(D+'sm_pos.csv',index=False); print('other nights: largest S/N within 6 arcsec',round(max(z[2] for z in Z),1),'in',len(Z),'images')
