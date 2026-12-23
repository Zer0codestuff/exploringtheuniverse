"""Like unk_neoztf4, with a statistic one image cannot fake: S/N of the stack after the best image is left out; prior of the orbit included as limit. unk_neoztf5.py ORBIT.json ZMAX"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; from unk_neoztf4 import *
def stat(off):
    A=np.zeros((7,len(G))); W=A.copy()
    for i,m in enumerate(M): ix,iy=np.rint(pos[i]+off[i]).astype(int).T; ny,nx=m['A'].shape; q=(ix>=0)&(iy>=0)&(ix<nx)&(iy<ny); q[q]&=m['ok'][iy[q],ix[q]]; A[i,q]=m['A'][iy[q],ix[q]]*m['Fe']; W[i,q]=m['W'][iy[q],ix[q]]*m['Fe']**2
    a,w=A.sum(0),W.sum(0); L_=np.array([(a-A[i])/np.sqrt(np.maximum(w-W[i],1e-9)) for i in range(7)]); return np.where((W>0).sum(0)>=4,L_.min(0),0),a/np.sqrt(np.maximum(w,1e-9)),A,W
T,F,A,W=stat(np.zeros((7,2))); j=T.argmax(); print('best: stack without its best image S/N %.1f, all %.1f, modes'%(T[j],F[j]),G[j].round(2)); f=A[:,j]/np.maximum(W[:,j],1e-9); e=1/np.sqrt(np.maximum(W[:,j],1e-9))
for i,m in enumerate(M): x,y=pos[i][j]; r,d=m['w'].all_pix2world([[x+m['xa'],y+m['ya']]],0)[0]; print('  %.4f %s light over prediction %.3f +- %.3f = mag %.2f  RA %.5f Dec %.5f'%(m['tm'],m['x'].filt,f[i],e[i],m['zp']-2.5*np.log10(max(f[i],1e-3)*m['Fe']),r,d) if W[i,j]>0 else '  %.4f masked'%m['tm'])
import pandas as pd; R_=[]
for i,m in enumerate(M):         # place of the trail in each image: light weighted fit within 3 pixels of the common orbit
    if not W[i,j]>0: continue
    x,y=pos[i][j]; ix,iy=int(round(x)),int(round(y)); b=np.where(m['ok'],m['A']/np.sqrt(np.maximum(m['W'],1e-12)),-9)[iy-3:iy+4,ix-3:ix+4]; q=np.unravel_index(b.argmax(),b.shape); sn=b[q]; X,Y=ix+q[1]-3,iy+q[0]-3; r,d=m['w'].all_pix2world([[X+m['xa'],Y+m['ya']]],0)[0]; v=m['p']; e_=max(1.0*1.3/max(sn,1),.3); L_=m['L']; R_.append(dict(t=m['tm'],band=m['x'].filt,ra=r,dec=d,sn=sn,ex=max(np.hypot(e_,L_/3.5/max(sn,1)*1.3),.3),ey=max(np.hypot(e_,L_/3.5/max(sn,1)*1.3),.3),mag=m['zp']-2.5*np.log10(max(f[i],1e-3)*m['Fe']),ratio=f[i],eratio=e[i],jd=m['x'].jd,offx=X-x,offy=Y-y))
R_=pd.DataFrame(R_); R_.to_csv(D+'arch/ztf_pos.csv',index=False); print(R_.round(3).to_string())
rng=np.random.default_rng(4); Z=[]; 
for _ in range(int(sys.argv[3]) if len(sys.argv)>3 else 1000): Z.append(stat(rng.uniform(12,100,(7,2))*rng.choice([-1,1],(7,2)))[0].max())
Z=np.array(Z); print('1000 nulls (whole search): median %.2f 99%% %.2f max %.2f; as good as real: %d'%(np.median(Z),np.quantile(Z,.99),Z.max(),(Z>=T[j]).sum()))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; fg,ax=plt.subplots(2,4,figsize=(16,8)); ax=ax.ravel(); st=0; sw=0
for i,m in enumerate(M):
    x,y=pos[i][j]; ix,iy=int(round(x)),int(round(y)); c=np.nan_to_num(m['c'][iy-20:iy+21,ix-20:ix+21]); ax[i].imshow(c,origin='lower',cmap='gray',vmin=-3*m['sd'],vmax=5*m['sd']); ax[i].set_title('%.3f %s'%(m['tm'],m['x'].filt)); 
    if W[i,j]>0: v=m['Fe']/m['sd']**2; st=st+np.clip(c,-4*m['sd'],6*m['sd'])*v; sw+=v*m['Fe']
from scipy.ndimage import gaussian_filter; ax[7].imshow(gaussian_filter(st/sw,1),origin='lower',cmap='gray'); ax[7].set_title('stack, smoothed'); plt.tight_layout(); plt.savefig(D+'ztffaint.png',dpi=60)
