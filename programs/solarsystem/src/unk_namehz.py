"""JPL Horizons position, uncertainty and magnitude of the named object at the first transit, for every name that did not fit; and of the object that fits instead."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,json,os,time; D='data/solarsystem/unk/'; JD=2455197.5; F=D+'names_hz.json'
def hz(name,jd):
    r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'{name};'" if name.isdigit() else f"'DES={name};'",OBJ_DATA="'NO'",EPHEM_TYPE="'OBSERVER'",CENTER="'500@-139479'",TLIST=f"'{jd:.6f}'",QUANTITIES="'1,9,36'",ANG_FORMAT="'DEG'",CSV_FORMAT="'YES'",TIME_TYPE="'TT'"),timeout=120).text
    if '$$SOE' not in r: return dict(err=r[-200:])
    l=[x.strip() for x in r.split('$$SOE')[1].split('$$EOE')[0].strip().split(',')]; f=[x for x in l[3:] if x!='']
    try: return dict(ra=float(f[0]),dec=float(f[1]),V=None if f[2]=='n.a.' else float(f[2]),sra=None if f[-2]=='n.a.' else float(f[-2]),sde=None if f[-1]=='n.a.' else float(f[-1]),raw=l)
    except Exception: return dict(err=str(l))
def main():
    s=pd.read_csv(D+'names.csv').set_index('source_id'); t=pd.read_parquet(D+'unnum.parquet',columns=['source_id','epoch','ra','dec','g_mag']).dropna(subset=['ra']).sort_values('epoch').groupby('source_id').first(); c=json.load(open(F)) if os.path.exists(F) else {}; k=s[s.cls!='right']; print(len(k))
    rnd=s[s.cls=='right'].sample(60,random_state=1); k=pd.concat([k,rnd])
    for sid,r in k.iterrows():
        for w,n in (('named',r.denomination),('own',r.own)):
            q=f'{sid}|{w}'
            if (q in c and 'err' not in c[q]) or not isinstance(n,str) or (w=='own' and r.cls=='right'): continue
            if w=='own' and n.startswith('('): n=n[1:n.index(')')]
            try: c[q]=hz(n.upper() if w=='named' else n,t.epoch[sid]+JD)
            except Exception as ex: print(q,repr(ex)[:80],flush=True); time.sleep(5); continue
            time.sleep(.15)
        if len(c)%50==0: json.dump(c,open(F,'w'))
    json.dump(c,open(F,'w')); print('done',len(c),'errors',sum('err' in x for x in c.values()))
def read():
    s=pd.read_csv(D+'names.csv').set_index('source_id'); t=pd.read_parquet(D+'unnum.parquet',columns=['source_id','epoch','ra','dec','g_mag']).dropna(subset=['ra']).sort_values('epoch').groupby('source_id').agg(ra=('ra','first'),dec=('dec','first'),g=('g_mag','mean'),nobs=('ra','size')); c=json.load(open(F)); R=[]
    for q,x in c.items():
        sid,w=q.split('|'); sid=int(sid); o=dict(sid=sid,w=w,err='err' in x)
        if 'err' not in x: p=t.loc[sid]; dx=((x['ra']-p.ra+180)%360-180)*np.cos(np.radians(p.dec))*3600; dy=(x['dec']-p.dec)*3600; o.update(sep=np.hypot(dx,dy),dx=dx,dy=dy,s3=np.hypot(x['sra'] or np.nan,x['sde'] or np.nan),V=x['V'],g=p.g)
        R.append(o)
    h=pd.DataFrame(R); a=h[h.w=='named'].set_index('sid').add_prefix('n_'); b=h[h.w=='own'].set_index('sid').add_prefix('o_'); s=s.join(a,how='inner').join(b); s['nobs']=t.nobs.reindex(s.index); s['sig']=s.n_s3/3; s['z']=s.n_sep/np.hypot(s.sig,.3); s['ndm']=s.n_V-s.n_g; r=s[s.cls=='right']; print('control, names that fit: JPL separation quantiles',r.n_sep.quantile([.5,.9,1]).round(2).tolist(),'z',r.z.quantile([.5,.9,1]).round(2).tolist(),'V-G',r.ndm.quantile([0,.5,1]).round(2).tolist()); s=s[s.cls!='right']
    s['wrong_pos']=(s.z>10)&(s.n_sep>5); s['wrong_mag']=s.ndm>2; s['ok']=(s.n_sep<5)|(s.z<=10)&~s.wrong_mag; s['ownok']=(s.o_sep<5); print(len(s),'errors',s.n_err.sum(),'| wrong position',s.wrong_pos.sum(),'too faint by 2 mag',s.wrong_mag.sum(),'either',(s.wrong_pos|s.wrong_mag).sum(),'true owner within 5 arcsec by JPL',s.ownok.sum()); s['wrong']=s.wrong_pos|s.wrong_mag; print(pd.crosstab(s.cls,[s.wrong,s.ownok])); s.to_csv(D+'names_hz.csv'); print(s[s.wrong][['denomination','nobs','cls','n_sep','sig','ndm','own','o_sep']].sort_values('nobs',ascending=False).head(25).round(2).to_string())
if __name__=='__main__': main() if sys.argv[1]=='run' else read()
