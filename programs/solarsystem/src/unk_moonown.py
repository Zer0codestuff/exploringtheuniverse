"""The moons that DR4 lists on purpose (type 2): is the listed name right at up to 12 transits? JPL Horizons, seen from Gaia. -> moons_own.csv"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import re,numpy as np,pandas as pd; from unk_name2 import hz,JD; D='data/solarsystem/unk/'
MN={}; exec(re.search(r'MN=\{.*?\}',open('programs/solarsystem/src/unk_wrong.py').read()).group(0)); N={v.lower():k for k,v in MN.items()}; N.update({'callirrhoe':517,'themisto':518,'praxidike':527,'kalyke':523,'megaclite':519,'taygete':520,'iocaste':524,'harpalyke':522,'chaldene':521,'albiorix':626,'siarnaq':629,'paaliaq':620,'tarvos':621,'ijiraq':622,'kiviuq':624,'ymir':619,'skathi':627,'prospero':718,'setebos':719,'stephano':720,'puck':715,'charon':901,'proteus':808,'nereid':802})
q=pd.read_parquet(D+'src.parquet').drop_duplicates('source_id'); q=q[q.type==2]; u=pd.read_parquet(D+'unnum.parquet',columns=['source_id','transit_id','epoch','ra','dec','g_mag']).dropna(subset=['ra']); R=[]
for x in q.itertuples():
    g=u[u.source_id==x.source_id].groupby('transit_id').mean().sort_values('epoch'); n=x.denomination.lower().strip(); c=N.get(n); r=dict(name=n,nt=len(g),nobs=x.n_observations,cmd=c)
    if c and len(g):
        k=g.iloc[sorted(set(np.linspace(0,len(g)-1,min(12,len(g))).astype(int)))]; h=hz(str(c),(k.epoch.values+JD).tolist())
        if h: h=np.array([[np.nan if y is None else y for y in z] for z in h],float); z=1.550505e-8*(JD+k.epoch.values-2443144.5)*24/3600; d=np.hypot((h[:,0]-k.ra.values)*np.cos(np.radians(k.dec.values))-h[:,2]*z,h[:,1]-k.dec.values-h[:,3]*z)*3600*1; d=np.hypot((h[:,0]-h[:,2]*z/np.cos(np.radians(h[:,1]))-k.ra.values)*np.cos(np.radians(k.dec.values)),h[:,1]-h[:,3]*z-k.dec.values)*3600; r.update(med=np.median(d),far=d.max(),bad=(d>1).sum(),tested=len(d),VG=np.nanmedian(h[:,4]-k.g_mag.values))
    R.append(r)
r=pd.DataFrame(R); r.to_csv(D+'moons_own.csv',index=False); print(r.round(2).to_string())
