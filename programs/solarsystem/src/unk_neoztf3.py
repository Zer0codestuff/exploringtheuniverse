"""One orbit for all ZTF images: walk the joint error region of the orbit and add the S/N (capped) at the place each orbit gives in every image. Null: the same with the maps moved. unk_neoztf3.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_neopred as P,unk_neoztf as N,unk_neoztf2 as N2,unk_link as L; from scipy.ndimage import maximum_filter; D=N.D; Q=L.Q
s=P.load(sys.argv[1]); l=pd.read_csv(D+'ztf_list.csv').sort_values('jd').head(7); M=[]; 
for _,x in l.iterrows(): m=N2.maps(s,x); m['x']=x; M.append(m)
t=np.array([m['tm'] for m in M]); o=np.array([Q.planets(x)[3] for x in t])+Q.topo(['I41']*len(t),t); c0,J,r=L.predict(s,t,o); w,E=np.linalg.eigh(s['C']); 
# main directions of the predicted places: singular vectors of all places together
J=np.swapaxes(J,1,2); A=(J@np.linalg.cholesky(s['C'])).reshape(-1,6)*L.AS; U,S_,V=np.linalg.svd(A,full_matrices=False); print('joint place modes, rms arcsec per image',np.round(S_/np.sqrt(len(t)),2))
B=(J@np.linalg.cholesky(s['C']))@V.T    # n,3,6: shift of the unit vector for one sigma of mode k
g1=np.arange(-4,4.001,.008); g2=np.arange(-4,4.001,.05); g3=np.array([-3,-2.,-1,0,1,2,3]) if S_[2]/np.sqrt(len(t))>.7 else np.array([0.]); G=np.stack(np.meshgrid(g1,g2,g3,indexing='ij'),-1).reshape(-1,3); print(len(G),'orbits')
def look(off,cap=8.):
    T=np.zeros((len(M),len(G)),np.float32)
    for i,m in enumerate(M):
        c=c0[i]+G@B[i][:,:3].T; a=np.degrees(np.arctan2(c[:,1],c[:,0])); d=np.degrees(np.arcsin(c[:,2]/np.linalg.norm(c,axis=1))); X,Y=m['w'].all_world2pix(np.c_[a,d],0).T; ix=np.round(X-m['xa']+off[i][0]).astype(int); iy=np.round(Y-m['ya']+off[i][1]).astype(int); ok=(ix>=0)&(iy>=0)&(ix<m['S'].shape[1])&(iy<m['S'].shape[0]); v=np.full(len(G),np.nan); v[ok]=m['Sm'][iy[ok],ix[ok]]; T[i]=v
    return T
for m in M: m['Sm']=maximum_filter(np.where(np.isfinite(m['S']),m['S'],-1),3)
def score(T): q=np.where(np.isfinite(T),np.clip(T,-3,8),0); return q.sum(0)-.5*(G**2).sum(1)/2,(np.nan_to_num(T)>4).sum(0)
T=look(np.zeros((7,2))); sc,n=score(T); k=np.argsort(-sc)[:4000]; used=[]; print('t',np.round(t,3))
for i in k:
    if any(np.abs(G[i,0]-G[j,0])<.06 and abs(G[i,1]-G[j,1])<.4 for j in used): continue
    used.append(i); print('score %.1f n>4 %d modes %s S/N %s'%(sc[i],n[i],np.round(G[i],2),np.round(T[:,i],1)))
    if len(used)>7: break
rng=np.random.default_rng(1); R=[]
for a in range(40):
    off=rng.uniform(25,120,(7,2))*rng.choice([-1,1],(7,2)); s1,n1=score(look(off)); R.append((s1.max(),n1.max()))
R=np.array(R); print('null (every map moved on its own) best score: median %.1f max %.1f; n>4 max:'%(np.median(R[:,0]),R[:,0].max()),np.bincount(R[:,1].astype(int)))
