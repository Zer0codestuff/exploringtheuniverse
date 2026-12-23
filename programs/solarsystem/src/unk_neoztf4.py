"""Deep ZTF stack at the place of the joint orbit: Gaia stars masked (radius grows with brightness), sum over images of the trail signal for all orbits within ZMAX sigma, common brightness relative to the prediction. Null: every map moved on its own. Injection gives the limit. unk_neoztf4.py ORBIT.json ZMAX"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,os,unk_neopred as P,unk_neoztf as N,unk_neoztf2 as N2,unk_link as L; from gdr4.tap import tap; from scipy.signal import fftconvolve
D=N.D; Q=L.Q; s=P.load(sys.argv[1]); ZM=float(sys.argv[2]); l=pd.read_csv(D+'ztf_list.csv').sort_values('jd').head(7); M=[]
for _,x in l.iterrows():
    m=N2.maps(s,x,half=420); p=m['p']; a,d=p[0][1],p[1][1]; G=tap(f"select ra,dec,phot_g_mean_mag as g from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{a:.3f},{d:.3f},0.17)) and phot_g_mean_mag<20.5"); X,Y=m['w'].all_world2pix(G[['ra','dec']].values,0).T; X-=m['xa']; Y-=m['ya']; c=m['c'].copy(); bad=~np.isfinite(m['S']); ny,nx=c.shape
    for u,v,g in zip(X,Y,G.g):
        r=2.2+max(0,(18.5-g)*1.1); i0,i1,j0,j1=[int(q) for q in (max(v-r,0),min(v+r+2,ny),max(u-r,0),min(u+r+2,nx))]
        if i1>i0 and j1>j0: yy,xx=np.mgrid[i0:i1,j0:j1]; bad[i0:i1,j0:j1]|=(xx-u)**2+(yy-v)**2<r*r
    g=~bad; sd=1.4826*np.median(abs(c[g]-np.median(c[g]))); c=np.where(g,np.clip(c,-6*sd,1e9),0); K=m['K'][::-1,::-1]; m['A']=fftconvolve(c,K,'same')/sd**2; m['W']=np.maximum(fftconvolve(g.astype(float),K**2,'same'),0)/sd**2; full=(K**2).sum()/sd**2; m['ok']=m['W']>.5*full; m['full']=full; col=.35 if x.filt=='zg' else -.1; m['Fe']=10**(-.4*(p[3][1]+col-m['zp'])); m['x']=x; M.append(m); sn=(m['A']/np.sqrt(np.maximum(m['W'],1e-12)))[m['ok']]; print('%.3f %s expected mag %.2f S/N %.0f; stars %d usable part %.2f; S/N map sd %.2f, >5: %.5f'%(m['tm'],x.filt,p[3][1]+col,m['Fe']*np.sqrt(full),len(G),m['ok'].mean(),sn.std(),(sn>5).mean()),flush=True)
t=np.array([m['tm'] for m in M]); o=np.array([Q.planets(x)[3] for x in t])+Q.topo(['I41']*len(t),t); c0,J,r=L.predict(s,t,o); K=np.linalg.cholesky(s['C']); B=np.swapaxes(J,1,2)@K; U,S_,V=np.linalg.svd(B.reshape(-1,6),full_matrices=False); B=B@V.T; rm=S_*L.AS/np.sqrt(len(t)); print('modes arcsec',rm.round(2)); g1=np.arange(-ZM,ZM+1e-6,.8/rm[0]); g2=np.arange(-ZM,ZM+1e-6,.8/rm[1]) if rm[1]>.8 else np.array([0.]); G=np.stack(np.meshgrid(g1,g2,indexing='ij'),-1).reshape(-1,2); print(len(G),'orbits'); pos=[]
for i,m in enumerate(M): c=c0[i]+G@B[i][:,:2].T; pos.append(m['w'].all_world2pix(np.c_[np.degrees(np.arctan2(c[:,1],c[:,0])),np.degrees(np.arcsin(c[:,2]/np.linalg.norm(c,axis=1)))],0)-[m['xa'],m['ya']])
def run(off,inj=0,k=None):
    a=np.zeros(len(G)); w=a.copy(); n=a.copy(); per=[]
    for i,m in enumerate(M):
        ix,iy=np.rint(pos[i]+off[i]).astype(int).T; ny,nx=m['A'].shape; q=(ix>=0)&(iy>=0)&(ix<nx)&(iy<ny); q[q]&=m['ok'][iy[q],ix[q]]; A=np.where(q,m['A'][np.clip(iy,0,ny-1),np.clip(ix,0,nx-1)],0.); W=np.where(q,m['W'][np.clip(iy,0,ny-1),np.clip(ix,0,nx-1)],0.); s1=np.clip(A,None,12*np.sqrt(np.maximum(W,1e-12))) if not inj else A
        if inj: d=np.hypot(ix-ix[k],iy-iy[k]); s1=s1+W*m['Fe']*inj*np.exp(-d**2/4/1.0**2)
        a+=s1*m['Fe']; w+=W*m['Fe']**2; n+=q; per.append(np.where(q,s1/np.sqrt(np.maximum(W,1e-12)),np.nan))
    return a/np.sqrt(np.maximum(w,1e-12))*(n>=3),a/np.maximum(w,1e-12),n,np.array(per)
if __name__=='__main__':
    T,f,n,per=run(np.zeros((7,2))); j=np.argsort(-T); used=[]; print('orbits with 3 or more usable images %.2f'%(n>=3).mean())
    for i in j[:20000]:
        if any(np.hypot(*((G[i]-G[q])*rm[:2]))<4 for q in used): continue
        used.append(i); print('S/N %.1f light/prediction %.3f (%.1f mag fainter) modes %s images %d each %s'%(T[i],f[i],-2.5*np.log10(max(f[i],1e-3)),G[i].round(2),n[i],per[:,i].round(1))); 
        if len(used)>5: break
    rng=np.random.default_rng(2); Z=[run(rng.uniform(15,90,(7,2))*rng.choice([-1,1],(7,2)))[0].max() for _ in range(100)]; th=np.quantile(Z,.99); print('null maxima: median %.1f, 99%% %.1f, max %.1f'%(np.median(Z),th,max(Z)))
    for mg in (1.5,2,2.5,3,3.5,4):
        ok=[]
        for _ in range(40): k=rng.integers(len(G)) if ZM<1 else np.argmin(((G-rng.normal(size=2))**2).sum(1)); T2=run(np.zeros((7,2)),10**(-.4*mg),k)[0]; i=T2.argmax(); ok.append(T2.max()>th and np.hypot(*((G[i]-G[k])*rm[:2]))<5)
        print('injected %.1f mag fainter than predicted: found %.2f'%(mg,np.mean(ok)),flush=True)
