"""One orbit for all ZTF images: walk the joint error region of the orbit and add the S/N (capped) at the place each orbit gives in every image. Null: the same with the maps moved. unk_neoztf3.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_neopred as P,unk_neoztf as N,unk_neoztf2 as N2,unk_link as L; from scipy.ndimage import maximum_filter; D=N.D; Q=L.Q
s=P.load(sys.argv[1]); l=pd.read_csv(D+'ztf_list.csv').sort_values('jd').head(7); M=[]; 
for _,x in l.iterrows(): m=N2.maps(s,x,half=int(__import__('os').environ.get('HALF','1200'))); m['x']=x; M.append(m)
t=np.array([m['tm'] for m in M]); o=np.array([Q.planets(x)[3] for x in t])+Q.topo(['I41']*len(t),t); c0,J,r=L.predict(s,t,o); w,E=np.linalg.eigh(s['C']); 
# main directions of the predicted places: singular vectors of all places together
J=np.swapaxes(J,1,2); A=(J@np.linalg.cholesky(s['C'])).reshape(-1,6)*L.AS; U,S_,V=np.linalg.svd(A,full_matrices=False); print('joint place modes, rms arcsec per image',np.round(S_/np.sqrt(len(t)),2))
B=(J@np.linalg.cholesky(s['C']))@V.T    # n,3,6: shift of the unit vector for one sigma of mode k
Z1=float(__import__('os').environ.get('ZMAX','18')); g1=np.arange(-Z1,Z1+.001,.015); g2=np.arange(-min(Z1,8),min(Z1,8)+.001,.08); g3=np.array([-3,-2.,-1,0,1,2,3]) if S_[2]/np.sqrt(len(t))>.7 else np.array([0.]); G=np.stack(np.meshgrid(g1,g2,g3,indexing='ij'),-1).reshape(-1,3); print(len(G),'orbits')
if 'NG' in __import__('os').environ:      # second direction: shift by a force away from the Sun (A1 in units of 1e-7 au/d2), first: main mode of the gravity orbit
    X0=Q.prop; R_=pd.read_csv(sys.argv[1].replace('.json','.csv')); import unk_tess3 as T3; Q.prop=lambda t0,Y,ng,ts: X0(t0,Y,np.tile([1e-7,0,0],(len(Y),1)),ts); s1=T3.joint(R_,s['y'],s['t0'],2.9)[0]; c1=L.predict(s1,t,o)[0]; Q.prop=X0; B=B.copy(); B[:,:,1]=c1-c0; G=np.stack(np.meshgrid(np.arange(-9,9.001,.025),np.arange(-4,4.001,.0085),[0.],indexing='ij'),-1).reshape(-1,3); print(len(G),'orbits with force; shift arcsec for 1e-7',np.round(np.linalg.norm(c1-c0,axis=1)*L.AS))
def look(off,cap=8.):
    T=np.zeros((len(M),len(G)),np.float32)
    for i,m in enumerate(M):
        c=c0[i]+G@B[i][:,:3].T; a=np.degrees(np.arctan2(c[:,1],c[:,0])); d=np.degrees(np.arcsin(c[:,2]/np.linalg.norm(c,axis=1))); X,Y=m['w'].all_world2pix(np.c_[a,d],0).T; ix=np.round(X-m['xa']+off[i][0]).astype(int); iy=np.round(Y-m['ya']+off[i][1]).astype(int); ok=(ix>=0)&(iy>=0)&(ix<m['S'].shape[1])&(iy<m['S'].shape[0]); v=np.full(len(G),np.nan); v[ok]=m['Sm'][iy[ok],ix[ok]]; T[i]=v
    return T
from scipy.ndimage import maximum_filter
def Z_(m,F): return np.logaddexp(-.5*((F-m['Fe'])/np.hypot(.25*m['Fe'],m['e']))**2,-8.)
for m in M:
    m['Fe']=10**(-.4*(m['p'][3][1]+(.35 if m['x'].filt=='zg' else -.1)-m['zp'])); e=m['sd']/np.sqrt((m['K']**2).sum()); m['e']=e; F=np.where(np.isfinite(m['S']),m['F'],np.nan); Z=lambda F:np.logaddexp(-.5*((F-m['Fe'])/np.hypot(.25*m['Fe'],e))**2,-8.); m['Sm']=np.where(np.isfinite(m['S']),maximum_filter(np.nan_to_num(Z(F),nan=-8.),3),np.nan); m['S1']=maximum_filter(np.nan_to_num(m['S'],nan=-9.),3); print('%.3f %s expected mag %.2f S/N %.0f'%(m['tm'],m['x'].filt,m['p'][3][1]+(.35 if m['x'].filt=='zg' else -.1),m['Fe']/e))
def score(T): return np.where(np.isfinite(T),T,-3.).sum(0)-.02*(G**2).sum(1),(np.nan_to_num(T,nan=-9)>-2).sum(0)
def seen(k):
    out=[]
    for i,m in enumerate(M):
        c=c0[i]+B[i][:,:3]@G[k]; a=np.degrees(np.arctan2(c[1],c[0]))%360; d=np.degrees(np.arcsin(c[2]/np.linalg.norm(c))); X,Y=m['w'].all_world2pix([[a,d]],0)[0]; ix,iy=int(round(X-m['xa'])),int(round(Y-m['ya'])); q=m['S1'][iy,ix] if 0<=ix<m['S'].shape[1] and 0<=iy<m['S'].shape[0] else np.nan; f=m['F'][max(iy-1,0):iy+2,max(ix-1,0):ix+2].max() if np.isfinite(q) else np.nan; out.append('%.1f/%.1f'%(q,m['zp']-2.5*np.log10(max(f,1e-3))))
    return out
FD=np.arange(-1.5,3.01,.3)
from scipy.ndimage import map_coordinates,binary_dilation
if 'VETO' in __import__('os').environ:       # a star residual is at the same sky place in the other images of the same field, the body is not
    S0=[np.nan_to_num(m['S'],nan=0.) for m in M]
    for i,m in enumerate(M):
        yy,xx=np.mgrid[:m['S'].shape[0],:m['S'].shape[1]]; bad=np.zeros(m['S'].shape,bool)
        for j,o_ in enumerate(M):
            if i==j or (m['x'].field,m['x'].ccd,m['x'].qid)!=(o_['x'].field,o_['x'].ccd,o_['x'].qid): continue
            g=np.arange(0,m['S'].shape[1],100),np.arange(0,m['S'].shape[0],100); gx,gy=[v.ravel() for v in np.meshgrid(*g)]; ra_,de_=m['w'].all_pix2world(np.c_[gx+m['xa'],gy+m['ya']],0).T; a_,b_=o_['w'].all_world2pix(np.c_[ra_,de_],0).T; A=np.c_[gx*0+1,gx,gy]; ca=np.linalg.lstsq(A,a_-o_['xa'],rcond=None)[0]; cb=np.linalg.lstsq(A,b_-o_['ya'],rcond=None)[0]; v=map_coordinates(binary_dilation(abs(S0[j])>3,iterations=3).astype(float),[cb[0]+cb[1]*xx+cb[2]*yy,ca[0]+ca[1]*xx+ca[2]*yy],order=0,cval=0.); bad|=v>0
        m['S']=np.where(bad,np.nan,m['S']); print('image',i,'vetoed part %.2f'%bad.mean())
def prep():
    for m in M:
        F=np.nan_to_num(m['F']); fin=np.isfinite(m['S']); m['Sm']=[np.where(fin,maximum_filter(np.logaddexp(-.5*((F-m['Fe']*q)/np.hypot(.35*m['Fe']*q,m['e']))**2,-8.),3)+.5*np.minimum((m['Fe']*q/np.hypot(.35*m['Fe']*q,m['e']))**2,16)*0,np.nan) for q in 10**(-.4*FD)]; m['nul']=[float(np.logaddexp(-.5*(m['Fe']*q/np.hypot(.35*m['Fe']*q,m['e']))**2,-8.)) for q in 10**(-.4*FD)]; m['S1']=maximum_filter(np.nan_to_num(m['S'],nan=-9.),3)
def search(off):
    best=np.full(len(G),-99.); bf=np.zeros(len(G)); nv=0; pos=[]
    for i,m in enumerate(M):
        c=c0[i]+G@B[i][:,:3].T; a=np.degrees(np.arctan2(c[:,1],c[:,0])); d=np.degrees(np.arcsin(c[:,2]/np.linalg.norm(c,axis=1))); X,Y=m['w'].all_world2pix(np.c_[a,d],0).T; ix=np.round(X-m['xa']+off[i][0]).astype(int); iy=np.round(Y-m['ya']+off[i][1]).astype(int); ok=(ix>=0)&(iy>=0)&(ix<m['S'].shape[1])&(iy<m['S'].shape[0]); pos.append((ix,iy,ok))
    for j,f in enumerate(FD):       # log likelihood ratio: body with this common fading against empty sky; image without data: 0
        t=np.zeros(len(G))
        for i,m in enumerate(M): ix,iy,ok=pos[i]; v=m['Sm'][j][iy[ok],ix[ok]]-m['nul'][j]; t[ok]+=np.nan_to_num(v)
        u=t>best; best[u]=t[u]; bf[u]=f
    return best-.02*(G**2).sum(1),bf
prep(); sc,n=search(np.zeros((7,2))); k=np.argsort(-sc)[:6000]; used=[]
for i in k:
    if any(abs(G[i,0]-G[j,0])<.06 and abs(G[i,1]-G[j,1])<.4 for j in used): continue
    used.append(i); print('score %.1f fade %.1f modes %s S/N/mag %s'%(sc[i],n[i],np.round(G[i],2),seen(i)))
    if len(used)>7: break
if len(sys.argv)>2:      # injection: a trail of the expected light at the place of one orbit in every map, faded by MAG magnitudes
    g0=np.array([2.37,-1.6,0.]); fade=10**(-.4*float(sys.argv[2])); from scipy.signal import fftconvolve
    for i,m in enumerate(M):
        c=c0[i]+B[i][:,:3]@g0; a=np.degrees(np.arctan2(c[1],c[0]))%360; d=np.degrees(np.arcsin(c[2]/np.linalg.norm(c))); X,Y=m['w'].all_world2pix([[a,d]],0)[0]; ix,iy=int(round(X-m['xa'])),int(round(Y-m['ya'])); n=m['K'].shape[0]//2; im=np.nan_to_num(m['c']); 
        if not (n<=ix<im.shape[1]-n and n<=iy<im.shape[0]-n): print('injection outside',i); continue
        im[iy-n:iy+n+1,ix-n:ix+n+1]+=m['K']*m['Fe']*fade; F=fftconvolve(im,m['K'][::-1,::-1],'same')/(m['K']**2).sum(); m['F']=F; m['S']=np.where(np.isfinite(m['S']),F/m['e'],np.nan); m['Sm']=np.where(np.isfinite(m['S']),maximum_filter(Z_(m,F),3),np.nan); m['S1']=maximum_filter(np.nan_to_num(m['S'],nan=-9.),3)
    prep(); sc,n_=search(np.zeros((7,2))); k=sc.argmax(); print('INJECTED at',g0,'fade',sys.argv[2],': best score %.1f at'%sc[k],np.round(G[k],2),'fade %.1f'%n_[k],seen(k)); sys.exit()
rng=np.random.default_rng(1); R=[]
for a in range(60):
    off=rng.uniform(25,120,(7,2))*rng.choice([-1,1],(7,2)); s1,n1=search(off); R.append((s1.max(),0))
R=np.array(R); print('null (every map moved on its own) best score: median %.1f max %.1f'%(np.median(R[:,0]),R[:,0].max()))
