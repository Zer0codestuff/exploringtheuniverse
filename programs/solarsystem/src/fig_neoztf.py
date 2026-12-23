import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt,unk_neopred as P,unk_neoztf as N,unk_neoztf2 as N2; from scipy.ndimage import map_coordinates
s=P.load(N.D+'best7.json'); l=pd.read_csv(N.D+'ztf_list.csv').sort_values('jd').head(7); f,ax=plt.subplots(7,1,figsize=(24,22))
for k,(_,x) in enumerate(l.iterrows()):
    m=N2.maps(s,x,half=500); w=m['w']; p=m['p']; ev,E=np.linalg.eigh(p[2][1]); q=[w.all_world2pix([[p[0][1]+z*E[0,1]/3600/np.cos(np.radians(p[1][1])),p[1][1]+z*E[1,1]/3600]],0)[0] for z in (-100,100)]; d=(q[1]-q[0])/200; n=np.array([-d[1],d[0]]); a=np.arange(-330,331,.8)[None]; b=np.arange(-45,45.1,.8)[:,None]; X=m['X']-m['xa']+d[0]*a+n[0]*b; Y=m['Y']-m['ya']+d[1]*a+n[1]*b; im=map_coordinates(np.nan_to_num(m['c']),[Y,X],order=1,cval=0); ax[k].imshow(im,origin='lower',cmap='gray',vmin=-3*m['sd'],vmax=9*m['sd'],extent=(-330,330,-45,45)); ax[k].set_title('%.3f %s trail %.1f px; injected copy at along -300, across 35'%(m['tm'],x.filt,m['L'])); u=np.array([np.cos(m['pa']),np.sin(m['pa'])]); 
    from scipy.ndimage import gaussian_filter
    A,B=a+300,b-35; al=(d[0]*u[0]+d[1]*u[1]); ac=(n[0]*u[0]+n[1]*u[1]); T=0
    for z in np.linspace(-.5,.5,9): T=T+np.exp(-((A-z*m['L']*al)**2+(B-z*m['L']*ac)**2)/2/1.0**2)/9/(2*np.pi)
    fe=10**(-.4*(x.V-.1+(.45 if x.filt=='zg' else 0)-m['zp'])); ax[k].imshow(im+T*fe,origin='lower',cmap='gray',vmin=-3*m['sd'],vmax=9*m['sd'],extent=(-330,330,-45,45))
plt.tight_layout(); plt.savefig(N.D+'ztfstrips.png',dpi=65)
