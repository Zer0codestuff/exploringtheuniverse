"""Positive control of the linker: the 113 movers that match MPC orbits are treated as unknown; their real ground observations are hidden in the isolated tracklet file. unk_poscon.py fetch | run NMAX | read NMAX  (NMAX tracklets per object, 0 = all)"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L,unk_known as K; D=L.D
def names():
    c=pd.read_csv(D+'census.csv').set_index('source_id'); R={}
    for f in 'AB':
        d=pd.read_csv(D+f'id{f}_type5.csv'); d['sid']=-d.sid.abs()
        for r in d.sort_values('sep').drop_duplicates('sid').itertuples():
            if r.sid in c.index and str(c.cls[r.sid]).startswith('real'): R.setdefault(r.sid,r.name if not r.name.startswith('(') else r.name[1:r.name.index(')')])
    return R
def fetch():
    N=names(); rows=[]; print(len(N),'movers',len(set(N.values())),'objects')
    for q,des in enumerate(sorted(set(N.values()))):
        try: R=K.obs(des)
        except Exception as ex: print(des,repr(ex)[:80],flush=True); continue
        for r in R:
            if r[3] not in('258','247','270','C51','C57','C53','274') and r[0]>-2920: rows.append((q,des,r[3],r[0],np.degrees(r[1])%360,np.degrees(r[2])))
    o=pd.DataFrame(rows,columns='q des st t ra dec'.split()).sort_values(['q','st','t']); o['id']=20_000_000+((o.q!=o.q.shift())|(o.st!=o.st.shift())|(o.t-o.t.shift()>.4)).cumsum(); o['trk']='H'+(o.id-20_000_000).astype(str); o['mag']=np.nan; o['band']='V'; o['cat']='V'; o.to_parquet(D+'hidden.parquet'); print(len(o),'observations',o.id.nunique(),'tracklets')
def mix(nmax,seed=4):
    o=pd.read_parquet(D+'hidden.parquet'); 
    n=o.groupby('id').t.agg(['size','min','max']); good=n.index[(n['size']>=2)&(n['max']-n['min']>.003)]; o=o[o.id.isin(good)]
    if nmax: k=o.drop_duplicates('id').groupby('q',group_keys=False).apply(lambda x:x.sample(min(len(x),nmax),random_state=seed)).id; o=o[o.id.isin(k)]
    g=o.groupby('id'); a,b=g.first(),g.last(); t=pd.DataFrame(dict(trk=a.trk,st=a.st,n=g.size(),t=g.t.mean(),t0=a.t,t1=b.t,ra0=a.ra,dec0=a.dec,ra1=b.ra,dec1=b.dec,mag=np.nan)); t['tid']=t.index; L.table(); L._t=pd.concat([L._t,t],ignore_index=True); L.itfobs(int(L._obs.index[0]) if L._obs is not None else int(L._t.tid.iloc[0])); L._obs=pd.concat([L._obs,o.set_index('id')[['trk','st','t','ra','dec','mag','band','cat']]]); return o
def run(nmax):
    N=names(); o=mix(nmax); own=o.drop_duplicates('id').set_index('trk').des; cnt=own.value_counts(); R=[]
    for sid,des in N.items():
        r=dict(id=int(sid),des=des,avail=int(cnt.get(des,0)),right=0,wrong=0)
        try: s,acc=L.grow([sid],verb=False)
        except Exception as ex: r['fail']=repr(ex)[:60]; R.append(r); continue
        for x in acc:
            if x[1]=='258': ok=N.get(int(x[0]))==des
            else: ok=own.get(x[0])==des
            r['right']+=int(ok); r['wrong']+=int(not ok)
        r.update(arc=float(np.ptp(s['t'])),wrongs=[f'{x[0]}:{x[1]} {x[2]:.0f} {x[5]:.1f}x{x[6]:.1f} {x[7]:.1f}' for x in acc if (N.get(int(x[0]))!=des if x[1]=='258' else own.get(x[0])!=des)]); R.append(r); print(r,flush=True); json.dump(R,open(D+f'poscon_{nmax}.json','w'))
    json.dump(R,open(D+f'poscon_{nmax}.json','w'))
def read(nmax):
    d=pd.DataFrame(json.load(open(D+f'poscon_{nmax}.json'))); s=pd.read_csv(D+'orb_type5.csv').set_index('source_id'); d['span']=s.span.reindex(d.id).values if 'span' in s else np.nan; d['ok']=d.right>0; print(len(d),'failed',d.get('fail',pd.Series(dtype=str)).notna().sum(),'objects with a right link',d.ok.sum(),'with a wrong link',(d.wrong>0).sum(),'right links',d.right.sum(),'wrong',d.wrong.sum()); print(d.groupby(pd.cut(d.span,[0,.1,.3,.45,.7,1.2,7])).agg(n=('ok','size'),linked=('ok','sum'),right=('right','sum'),wrong=('wrong','sum'),avail=('avail','median'))); print(d[d.wrong>0][['id','des','right','wrong','wrongs']].to_string())
if __name__=='__main__': fetch() if sys.argv[1]=='fetch' else (run if sys.argv[1]=='run' else read)(int(sys.argv[2]))
