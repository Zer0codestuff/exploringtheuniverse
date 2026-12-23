"""Sources whose first transit lies on a planetary moon: which moon at EVERY transit? All moons of the planet, JPL Horizons, seen from Gaia. unk_moonall.py run | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os; from unk_name2 import hz,JD; D='data/solarsystem/unk/'; F=D+'moonall.json'
M={5:list(range(501,517)),6:list(range(601,619)),7:list(range(701,728)),8:list(range(801,815))}
def tr():
    w=pd.read_csv(D+'wrong_names.csv'); w=w[w.kind=='moon of a planet']; m=pd.read_csv(D+'names_moons.csv').set_index('sid').moon; u=pd.read_parquet(D+'unnum.parquet',columns=['source_id','transit_id','epoch','ra','dec','g_mag']); u=u[u.source_id.isin(w.source_id)]
    t=u.groupby(['source_id','transit_id']).agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean'),g=('g_mag','mean'),n=('ra','size')).reset_index(); t['planet']=(t.source_id.map(m)//100).astype(int); t['name']=t.source_id.map(w.set_index('source_id').denomination); return t.sort_values('t')
if __name__=='__main__':
    t=tr(); print(len(t),'transits',t.groupby('planet').size().to_dict(),flush=True); C=json.load(open(F)) if os.path.exists(F) else {}
    if sys.argv[1]=='run':
        for p,g in t.groupby('planet'):
            for m in M[p]:
                for a in range(0,len(g),40):
                    k=f'{m}|{a}'
                    if k not in C: C[k]=dict(t=g.t.values[a:a+40].tolist(),o=hz(str(m),(g.t.values[a:a+40]+JD).tolist())); json.dump(C,open(F,'w'))
        print('done')
    R=[]
    for p,g in t.groupby('planet'):
        g=g.reset_index(drop=True); B=[]
        for m in M[p]:
            o=[x for a in range(0,len(g),40) for x in (C.get(f'{m}|{a}',{}).get('o') or [[np.nan]*5]*len(g.t.values[a:a+40]))]; B.append(np.array([[np.nan if y is None else y for y in x] for x in o],float))
        B=np.array(B); z=1.550505e-8*(2455197.5+g.t.values-2443144.5)*24/3600; B[:,:,0]-=B[:,:,2]*z/np.cos(np.radians(B[:,:,1])); B[:,:,1]-=B[:,:,3]*z; s=np.hypot((B[:,:,0]-g.ra.values)*np.cos(np.radians(g.dec.values)),B[:,:,1]-g.dec.values)*3600; s=np.where(np.isfinite(s),s,1e9); j=s.argmin(0); i=np.arange(len(g)); g['moon']=np.array(M[p])[j]; g['sep']=s[j,i]; g['V']=B[j,i,4]; g['sep2']=np.sort(s,0)[1]; R.append(g)
    r=pd.concat(R); r.to_csv(D+'moon_transits.csv',index=False); print('within 1 arcsec',(r.sep<1).sum(),'within 3',(r.sep<3).sum(),'of',len(r)); print(r.groupby('source_id').agg(name=('name','first'),nt=('sep','size'),moons=('moon',lambda x:sorted(set(x))),far=('sep','max'),VG=('V','median')).query('far>1').to_string()); print(r[r.sep>1].round(2).to_string())
