import json,glob,pandas as pd,numpy as np; D='data/solarsystem/pm/'
d=pd.DataFrame([x for f in glob.glob(D+'a2c?.json') for x in json.load(open(f))])
for v in 'vmt': d['d'+v]=d['d_'+v].str[0]; d['e'+v]=d['e_'+v].str[0]
d=d[(d.sA2>0)&(d.nat>0)]; sm=1/np.maximum(d.sA2,0)
for v in 'vmt':
    own=(d['d'+v]/d['e'+v]).abs(); c=d[d['e'+v]<2*d.sA2]; z=(c['d'+v]/c.sA2).abs(); print('ATLAS',{'v':1.,'m':.5,'t':.25}[v],'arcsec | all %d: shift in own error median %.3f 95%% %.2f max %.2f, above 1: %d | comparable to JPL (own error below twice JPL): %d, shift/JPL error median %.3f 95%% %.2f max %.2f, above 1: %d, above 0.5: %d'%(len(d),own.median(),own.quantile(.95),own.max(),(own>1).sum(),len(c),z.median(),z.quantile(.95),z.max(),(z>1).sum(),(z>.5).sum()))
c=d[d.em<2*d.sA2].copy(); c['z']=c.dm/c.sA2; c['zt']=c.dt/c.sA2; print(c.sort_values('zt',key=abs,ascending=False)[['des','name','H','n','nat','A2','sA2','em','dv','dm','dt','z','zt']].head(12).round(4).to_string(index=False)); print(d[d.des.isin(['29075','101955','99942'])][['des','n','nat','A2','sA2','ev','em','et','dv','dm','dt']].round(4).to_string(index=False)); c.drop(columns=[k for k in c if k.startswith(('d_','e_','w_'))]).to_csv(D+'a2shift.csv',index=False)
