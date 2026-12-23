"""Tables and figure of the node asteroid-positions-miss-star-motions."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; import atlas as A,total as TT; from joint import code; from astropy_healpix import healpy as hp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
N='nodes/asteroid-positions-miss-star-motions/'
f=np.load('data/solarsystem/pm/starfield.npy'); th,ph=hp.pix2ang(16,np.arange(3072),nest=True); pd.DataFrame(dict(pixel=np.arange(3072),ra=np.degrees(ph).round(3),dec=(90-np.degrees(th)).round(3),pmra_cosdec=f[:,0].round(2),pmdec=f[:,1].round(2))).to_csv(N+'star_motions.csv',index=False)
d=A.load(); d['Z']=TT.total(d); A.pmat=lambda ra,de,M,ns=16:M[hp.ang2pix(16,np.pi/2-np.radians(de),ra,nest=True)]; S=lambda *a:np.isin(d['st'],[code(s) for s in a]); C={'ATLAS (Gaia2)':(S('T05','T08','M22','W68','R17')&(d['cat']==86),'#c1440e','o'),'Catalina (Gaia2)':(S('G96')&(d['cat']==86),'#2b6cb0','s'),'Pan-STARRS (Gaia1 with public debiasing, Gaia3E)':(S('F51','F52')&np.isin(d['cat'],[85,88]),'#4a7c59','^'),'P07 (Gaia2)':(S('P07')&(d['cat']==86),'#7b5ea7','D')}
fig,ax=plt.subplots(1,3,figsize=(15,4.6)); T=[]
x=np.linspace(2015.5,2027,2); ax[0].plot(x,x-2015.5,'k--',lw=1,label='stars never moved from 2015.5')
for n,(q,c,m) in C.items():
    d0=dict(d); d0['R']=d['Z']; y=A.years(d0,q,f,(0,1),np.arange(2018.5,2027.1,1.)); y=y[np.isfinite(y[:,0])]; ax[0].errorbar(y[:,0],y[:,1],y[:,2],fmt=m,color=c,ms=5,label=n); T+=[dict(survey=n,year=a,years_missing=b,error=e) for a,b,e in y]
ax[0].set_ylabel('years of star motion missing'); ax[0].set_xlabel('year of observation'); ax[0].set_ylim(-2,34); ax[0].legend(fontsize=8,frameon=False,loc='upper left'); ax[0].axhline(0,color='.8',lw=.8,zorder=0); pd.DataFrame(T).round(3).to_csv(N+'years_missing.csv',index=False)
q=C['ATLAS (Gaia2)'][0]&(d['t']>2024); ra=np.degrees(d['ra'][q]); b=np.arange(0,361,20); X=.5*(b[1:]+b[:-1]); P=-A.pmat(d['ra'][q],d['de'][q],f)*(d['t'][q]-2015.5)[:,None]
for k,(l,c) in enumerate((('RA','#c1440e'),('Dec','#2b6cb0'))):
    i=np.digitize(ra,b)-1; ax[1].plot(X,[np.median(d['Z'][q][i==j,k]) for j in range(len(X))],'o',color=c,label=l+' measured'); ax[1].plot(X,[np.mean(P[i==j,k]) for j in range(len(X))],'-',color=c,label=l+' expected from unmoved stars')
ax[1].set_xlabel('right ascension (deg)'); ax[1].set_ylabel('ATLAS position minus orbit, 2024 to 2026 (mas)'); ax[1].legend(fontsize=8,frameon=False)
g=[(2019.7,49,38),(2022.6,60,39),(2025.3,74,42)]; g=np.array(g); ax[2].plot(g[:,0],g[:,1],'o-',color='#c1440e',label='ATLAS as reported'); ax[2].plot(g[:,0],g[:,2],'o-',color='#2b6cb0',label='ATLAS corrected'); ax[2].set_ylim(0,85); ax[2].set_xlabel('year of observation'); ax[2].set_ylabel('scatter of season means in RA (mas)'); ax[2].legend(fontsize=8,frameon=False)
for a in ax: a.spines[['top','right']].set_visible(False)
fig.tight_layout(); fig.savefig(N+'figure1.png',dpi=130); print(pd.DataFrame(T).round(2).to_string(index=False))
