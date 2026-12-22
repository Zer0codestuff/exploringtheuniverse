"""Mass solution from the finished bins: ms.py [bins done are read automatically]"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import masses as M, numpy as np, pandas as pd, ephem as E
from fm import refmass
T=M.load(); ref=refmass(); F=M.info(T); f=E.AU**3/86400**2/E.K; print(len(T),'targets',len(F),'bodies; forecast error below .1 .2 .33 .5 1 2:',[sum(v[0]<q for v in F.values()) for q in (.1,.2,.33,.5,1,2)])
keep=sorted(a for a,v in F.items() if v[0]<1.); pr=lambda a:3.   # nearly free: sigma 300 percent
x,e,C=M.solve(T,keep,pr)
r=[(a,F[a][1],F[a][2]*f,F[a][0],ref[a][1]/ref[a][0] if a in ref else np.nan,x[i],e[i]) for i,a in enumerate(keep)]
d=pd.DataFrame(r,columns=['num','n','GMref','fc','epri','dm','edm']); ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); d['D']=ph.D.reindex(d.num).values; d['name']=ph.name.reindex(d.num).values if 'name' in ph else ''
d['GM']=d.GMref*(1+d.dm); d['eGM']=d.GMref*d.edm; d['rho']=d.GM/6.6743e-20/(np.pi/6*(d.D*1e3)**3)*1e-9*1e9/1e3*1; d['rho']=d.GM*1e9/6.6743e-11/(np.pi/6*(d.D*1e3)**3)/1e3; d['snr']=d.GM/d.eGM; d.to_parquet('data/solarsystem/cat/ms.parquet')
print('SNR > 3, 5, 10, 20, 50:',[(d.snr>q).sum() for q in (3,5,10,20,50)]); print(d.sort_values('snr',ascending=False).head(40).round(4).to_string())
q=d[d.epri.notna()&(d.epri<.3)&(d.edm<.5)]; z=q.dm/np.hypot(q.edm,q.epri); print('pull against the reference catalogue: n',len(q),'rms %.2f robust %.2f'%(np.sqrt(np.mean(z**2)),1.48*np.median(np.abs(z))))
print(d[d.num.isin([33,242,542,798,3176,1337,642,706,4003,16,22,87,45,1,2,4,10])].round(4).to_string())
