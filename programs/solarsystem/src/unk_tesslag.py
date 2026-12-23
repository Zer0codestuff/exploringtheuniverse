"""Does the TESS light keep the time table of the orbit? The body is looked for along the same path but too early or too late by a lag (hours): only a moving body peaks at lag 0. Also S/N map around the place, by period. unk_tesslag.py ORBIT.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_tess2 as T2,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=T2.D; q=json.load(open(sys.argv[1])); y,t0=np.array(q['y']),q['t0']; W=((-3.2,-.2),(-.2,1.8),(3.8,5.2),(8.8,10.4),(10.4,12.3)); tp0=T2.path; f,ax=plt.subplots(2,5,figsize=(20,8)); out={}
def stat(S): 
    n=d=0.
    for s in S: p=T2.psf(s,0.,0.)[0]; n+=(p*s['im']/s['v']).sum(); d+=(p*p/s['v']).sum()
    return n,d
for lag in (0,-24,-12,-8,-6,-4,-3,-2,-1,1,2,3,4,6,8,12,24):
    T2.path=lambda y,t0,tp,t,lag=lag: tp0(y,t0,tp,t+lag/24); r=[]
    for k,(a,b) in enumerate(W):
        S=T2.stamps(y,t0,a,b,h=12); n,d=stat(S); r.append((n,d))
        if lag==0:
            g=np.arange(-9,9.1,.5); gx,gy=[v.ravel() for v in np.meshgrid(g,g)]; N=np.zeros(len(gx)); E=N.copy()
            for s in S: p=T2.psf(s,gx,gy); N+=np.einsum('kyx,yx->k',p,s['im']/s['v']); E+=np.einsum('kyx,yx->k',p**2,1/s['v'])
            sn=(N/np.sqrt(E)).reshape(len(g),-1); h=ax[0,k].imshow(sn,origin='lower',extent=(-9,9,-9,9),vmin=-4,vmax=12); ax[0,k].set_title(f'S/N map, days {a} to {b}'); plt.colorbar(h,ax=ax[0,k]); w=sum(1/s['v'] for s in S); ax[1,k].imshow(sum(s['im']/s['v'] for s in S)/w,origin='lower',extent=(-12,12,-12,12),cmap='gray')
    r=np.array(r); out[lag]=(r[:,0]/np.sqrt(r[:,1])).round(1).tolist()+[round(float(r[:,0].sum()/np.sqrt(r[:,1].sum())),1)]; print('lag %+d h'%lag,out[lag],flush=True)
plt.tight_layout(); plt.savefig(D+'tesslag.png',dpi=60)
