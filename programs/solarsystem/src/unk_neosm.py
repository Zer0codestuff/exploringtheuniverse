"""Exact places of the body in the SkyMapper images: Gaussian drawn along the motion, WCS corrected with Gaia stars of the same cutout. Writes arch/sm_pos.csv. unk_neosm.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_neopred as P,unk_neoztf as N,unk_link as L; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares; from gdr4.tap import tap
D=N.D+'arch/'; h=pd.read_csv(D+'sm_hits.csv'); s=P.load(sys.argv[1]); h=h[h.band.isin(['g','r','i'])]; c=h.iloc[0]
G=tap(f"select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag as g,ref_epoch from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{c.ra:.4f},{c.dec:.4f},0.05)) and phot_g_mean_mag<20"); dt=2019.268-G.ref_epoch; pm=G.pmra.notna(); G['ra_']=G.ra+np.where(pm,G.pmra*dt,0)/3.6e6/np.cos(np.radians(G.dec)); G['de_']=G.dec+np.where(pm,G.pmdec*dt,0)/3.6e6
def fit(im,X,Y,sd,vx=0.,vy=0.,r=7,fw=None):
    ix,iy=int(round(X)),int(round(Y)); y,x=np.mgrid[iy-r:iy+r+1,ix-r:ix+r+1]; b=im[iy-r:iy+r+1,ix-r:ix+r+1]
    if b.shape!=(2*r+1,2*r+1) or not np.isfinite(b).all(): return None
    u=np.linspace(-.5,.5,9); m=lambda p:p[3]+p[2]*np.mean([np.exp(-((x-p[0]-k*vx)**2+(y-p[1]-k*vy)**2)/2/(p[4] if fw is None else fw)**2) for k in u],0); q=least_squares(lambda p:((m(p)-b)/sd).ravel(),[X,Y,b.max()-np.median(b),np.median(b)]+([2.] if fw is None else []),x_scale=[1,1,100,10]+([1] if fw is None else [])); C=np.linalg.pinv(q.jac.T@q.jac); return q.x,np.sqrt(np.diag(C)),2*q.cost/(b.size-len(q.x))
out=[]
for _,x in h.iterrows():
    f=fits.open(D+f'smimg_{x.unique_image_id}.fits'); f=f[0] if f[0].data is not None else f[1]; im=f.data.astype(float); w=WCS(f.header); sd=1.4826*np.nanmedian(abs(im-np.nanmedian(im))); X,Y=w.all_world2pix(np.c_[G.ra_,G.de_],0).T; R=[]
    for a,b,g in zip(X,Y,G.g):
        if g>18.5 or not (10<a<im.shape[1]-10 and 10<b<im.shape[0]-10) or np.hypot(X-a,Y-b)[np.hypot(X-a,Y-b)>0].min()<8: continue
        q=fit(im,a,b,sd)
        if q and np.hypot(q[0][0]-a,q[0][1]-b)<2.5 and q[0][2]<4e4: R.append((a,b,q[0][0]-a,q[0][1]-b,q[0][4],g,q[0][2]*2*np.pi*q[0][4]**2))
    R=np.array(R); o=np.median(R[:,2:4],0); k=np.hypot(*(R[:,2:4]-o).T)<.6; o=R[k,2:4].mean(0); rm=R[k,2:4].std(0); fw=np.median(R[k,4]); t=x.t; p=N.place(s,np.array([t-50/86400,t,t+50/86400]),st='Q55'); V=w.all_world2pix(np.c_[p[0],p[1]],0); vx,vy=V[2]-V[0]; best=None
    for a in (-4,-2,0,2,4):
        for b in (-4,-2,0,2,4):
            q=fit(im,V[1][0]+a,V[1][1]+b,sd,vx,vy,7,fw)
            if q and np.hypot(*(q[0][:2]-V[1]))<8 and q[0][2]>0 and (best is None or q[2]<best[2]): best=q
    q=best; ra,de=w.all_pix2world([[q[0][0]-o[0],q[0][1]-o[1]]],0)[0]; fl=q[0][2]*2*np.pi*fw**2; zp=np.median(R[k,5]+2.5*np.log10(R[k,6])); e=np.hypot(q[1][:2]*.497,rm*.497/np.sqrt(k.sum())); out.append(dict(t=t,mjd=x.mjd_obs+50/86400,band=x.band,ra=ra,dec=de,ex=e[0],ey=e[1],dra=(ra-p[0][1])*3600*np.cos(np.radians(de)),ddec=(de-p[1][1])*3600,sn=q[0][2]/q[1][2],mag_G=zp-2.5*np.log10(fl),chi2=q[2],image=x.unique_image_id)); print(x.band,'stars',k.sum(),'WCS shift px',o.round(2),'scatter',rm.round(2),'seeing sigma px %.2f'%fw,'trail px %.1f'%np.hypot(vx,vy))
o=pd.DataFrame(out); print(o.round(4).to_string()); o.to_csv(D+'sm_pos.csv',index=False)
