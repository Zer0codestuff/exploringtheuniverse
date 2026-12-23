import json,glob,pandas as pd,numpy as np; D='data/solarsystem/pm/'
d=pd.DataFrame([x for k in (0,1) for x in json.load(open(D+f'neo{k}.json'))]); print(len(d),'objects read; risk list',int(d.sentry.sum()),'with affected positions',int((d.nat>0).sum()),'of them on the risk list',int(((d.nat>0)&d.sentry).sum()))
g=d[d.nat>0]
for lab,s in (('risk list',g[g.sentry]),('close approachers',g[~g.sentry])):
    for v in 'vmt': S=s['S_'+v].dropna(); W=s['weak_'+v].dropna(); print(lab,v,'n',len(S),'whole orbit shift (sigma, 6 parameters): median %.3f 95%% %.2f max %.2f above 1: %d | along the worst known direction: median %.3f 95%% %.2f max %.2f above 1: %d'%(S.median(),S.quantile(.95),S.max(),(S>1).sum(),W.median(),W.quantile(.95),W.max(),(W>1).sum()))
R=[]
for _,x in g.iterrows():
    for v in 'vmt':
        c=x.get('ca_'+v)
        if isinstance(c,list):
            for q in c: R.append((x.des,v,*q))
r=pd.DataFrame(R,columns='des w date dist sj d0 so sh'.split()); r['ok']=(abs(r.d0-r.dist)<.05*r.dist+10*r.sj)
for v in 'vmt': q=r[(r.w==v)&r.ok]; z=(q.sh/q.sj).abs(); zo=(q.sh/q.so).abs(); print('coming approaches',v,'n',len(q),'of',(r.w==v).sum(),'objects',q.des.nunique(),'own/JPL error median %.2f'%(q.so/q.sj).median(),'shift/JPL error median %.3f 95%% %.2f max %.2f above 1: %d | shift/own error max %.2f above 1: %d | km median %.1f max %.0f'%(z.median(),z.quantile(.95),z.max(),(z>1).sum(),zo.max(),(zo>1).sum(),q.sh.abs().median(),q.sh.abs().max()))
q=r[(r.w=='m')&r.ok].copy(); q['z']=q.sh/q.sj; print(q.sort_values('z',key=abs,ascending=False).head(6).round(3).to_string(index=False)); s=g[g.sentry]; print(s.sort_values('S_m',ascending=False)[['des','n','nat','arc','resid','S_v','S_m','S_t','weak_m']].head(6).round(3).to_string(index=False))
for v in 'vmt': q=r[(r.w==v)&r.ok&(r.so<2*r.sj)]; z=(q.sh/q.sj).abs(); print('coming approaches with own error below twice JPL',v,'n',len(q),'objects',q.des.nunique(),'shift/JPL error median %.3f 95%% %.2f max %.2f above 1: %d; above .5: %d; km median %.1f 95%% %.0f max %.0f'%(z.median(),z.quantile(.95),z.max(),(z>1).sum(),(z>.5).sum(),q.sh.abs().median(),q.sh.abs().quantile(.95),q.sh.abs().max()))
print(q.assign(z=q.sh/q.sj).sort_values('z',key=abs,ascending=False).head(6).round(3).to_string(index=False))
for v in 'vmt': q=r[(r.w==v)&r.ok&(r.so<2*r.sj)]; print(v,'same approaches, shift in own error: max %.2f above 1: %d'%((q.sh/q.so).abs().max(),((q.sh/q.so).abs()>1).sum()))
