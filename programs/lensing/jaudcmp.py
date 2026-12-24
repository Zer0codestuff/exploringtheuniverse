import sys; sys.path.insert(0,'programs/lensing'); from jaudfit import *; import json, glob
d=load(); t=pd.read_parquet('data/dynamics/jup/near_blind.parquet'); print(t.columns.tolist(),len(t)); s=json.load(open('data/dynamics/jup/secret.json'))
for p in s: k=t.planet==p; t.loc[k,'y0']=t.y[k]-(s[p][0]*t.main[k]+s[p][1]*t.quad[k]+s[p][2]*t.inst[k])
d['jd']=d.tc/86400; t['k']=((t.jd-t.jd.min())*0); from numpy import round
LB=1.550519768e-8; d['jd']=2455197.5+d.tc/86400-LB*((2455197.5-2443144.5003725)+d.tc/86400); d['key']=np.floor(d.jd*8640/2).astype('int64'); t['key']=np.floor(t.jd*8640/2).astype('int64')
m=d.merge(t,on=['sid','key'],suffixes=('','_t')); print('matched',len(m),'of',len(d),len(t))
for p,g in m.groupby('planet'):
    g=g[(g.b>45)&(g.b<3600)]; f=lambda a,b:(np.corrcoef(a,b)[0,1].round(5),(np.median(b/a)).round(5))
    print(p,'main',f(g.main,g.main_t),'inst',f(g.inst,g.inst_t),'al',f(g.al,g['al_t']),'ac',f(g.ac,g.ac_t),'resid corr',np.corrcoef(g.y,g.y0)[0,1].round(3),'diff rms',1.48*np.median(abs(g.y-g.y0)),'time diff s',np.percentile((g.jd-g.jd_t)*86400,[1,50,99]).round(2)); print('  dal arcsec',np.percentile(g.al-g.al_t,[1,50,99]).round(3))
    k=g.b<200; print('   sums inst*y', (g.inst*g.y)[k].sum(),(g.inst_t*g.y0)[k].sum())
m.to_parquet(OUT+'/match.parquet')
