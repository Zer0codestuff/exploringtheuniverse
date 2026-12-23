"""Second, independent sign for every wrong name: motion inside the transit (along scan) and brightness, for the named object and for the body that fits; also the place at the last transit. JPL Horizons, seen from Gaia. unk_name2.py run | read"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,json,os,time; from concurrent.futures import ThreadPoolExecutor; D='data/solarsystem/unk/'; F=D+'name2.json'; JD=2455197.5
def hz(cmd,jds):
    for a in range(4):
        try:
            r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'{cmd}'",OBJ_DATA="'NO'",EPHEM_TYPE="'OBSERVER'",CENTER="'500@-139479'",TLIST=' '.join(f"'{x:.6f}'" for x in jds),QUANTITIES="'1,3,9'",ANG_FORMAT="'DEG'",CSV_FORMAT="'YES'",TIME_TYPE="'TT'",EXTRA_PREC="'YES'"),timeout=120).text
            if '$$SOE' in r: break
            if 'No matches' in r or 'Multiple' in r: return None
        except requests.RequestException: pass
        time.sleep(3)
    else: return None
    O=[]
    for l in r.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n'):
        f=[x.strip() for x in l.split(',')][3:]; O.append([None if x in('n.a.','') else float(x) for x in f[:5]])
    return O
def main():
    w=pd.read_csv(D+'wrong_names.csv').set_index('source_id'); m=pd.read_csv(D+'names_moons.csv').set_index('sid'); v=pd.read_parquet(D+'vel_unnum.parquet'); C=json.load(open(F)) if os.path.exists(F) else {}
    o=pd.read_parquet(D+'unnum.parquet',columns=['source_id','transit_id','epoch']); T={s:sorted(g.epoch.groupby(g.transit_id).mean()) for s,g in o[o.source_id.isin(w.index)].groupby('source_id')}
    jobs=[]
    for s,r in w.iterrows():
        t=T[s]; k=[t[i] for i in sorted(set(np.linspace(0,len(t)-1,min(len(t),6)).astype(int)))]; 
        for kind,c in (('named',f'DES={r.denomination.upper()};'),('right',None if not isinstance(r.really,str) else (str(int(m.moon[s])) if r.kind=='moon of a planet' else (r.really[1:r.really.index(')')]+';' if r.really.startswith('(') else f'DES={r.really};')))):
            if c and f'{s}|{kind}' not in C: jobs.append((f'{s}|{kind}',c,k))
    print(len(jobs),'queries',flush=True)
    def f(j): return j[0],dict(t=j[2],o=hz(j[1],[x+JD for x in j[2]]))
    with ThreadPoolExecutor(2) as e:
        for i,(k,x) in enumerate(e.map(f,jobs)):
            C[k]=x
            if i%25==0: json.dump(C,open(F,'w'))
    json.dump(C,open(F,'w')); print('done',len(C),'empty',sum(x['o'] is None for x in C.values()))
def read():
    w=pd.read_csv(D+'wrong_names.csv').set_index('source_id'); C=json.load(open(F)); v=pd.read_parquet(D+'vel_unnum.parquet').set_index('source_id'); o=pd.read_parquet(D+'unnum.parquet',columns=['source_id','transit_id','epoch','ra','dec','g_mag','position_angle_scan']); O={s:g.groupby('transit_id').agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean'),g=('g_mag','mean')).sort_values('t') for s,g in o[o.source_id.isin(w.index)].groupby('source_id')}; R=[]
    for s in w.index:
        r=dict(source_id=s); vt=v.loc[[s]] if s in v.index else None
        for k in ('named','right'):
            x=C.get(f'{s}|{k}')
            if not x or not x['o']: continue
            g=O[s]; S=[];DV=[];DR=[]
            for t,h in zip(x['t'],x['o']):
                q=g.iloc[(g.t-t).abs().argmin()]; S.append(np.hypot((h[0]-q.ra)*np.cos(np.radians(q.dec)),h[1]-q.dec)*3600)
                if h[4] is not None and np.isfinite(q.g): DV.append(h[4]-q.g)
                if vt is not None:
                    z=vt.iloc[(vt.t-t).abs().argmin()]
                    if abs(z.t-t)<.01: DR.append(z.val-(h[2]*np.sin(z.pa)+h[3]*np.cos(z.pa)))
            r.update({f'{k}_sep_med':np.median(S),f'{k}_sep_max':max(S),f'{k}_VG':np.median(DV) if DV else np.nan,f'{k}_rate':np.median(np.abs(DR)) if DR else np.nan})
        R.append(r)
    d=w.join(pd.DataFrame(R).set_index('source_id')); K=d[d.right_sep_med.notna()]; print(len(d),'wrong names; right body with JPL places',len(K),'median place difference arcsec %.2f, 95%% %.2f, max %.1f'%(K.right_sep_med.median(),K.right_sep_med.quantile(.95),K.right_sep_max.max())); print('along-scan speed against the right body: within 1.5 arcsec/h',(K.right_rate<1.5).sum(),'of',K.right_rate.notna().sum(),'; against the named object',(K.named_rate<1.5).sum(),'of',K.named_rate.notna().sum()); print('V-G right body quantiles',K.right_VG.quantile([.05,.5,.95]).round(2).tolist(),'n',K.right_VG.notna().sum(),'; named',d.named_VG.quantile([.05,.5,.95]).round(2).tolist()); ok2=(K.right_rate<1.5)|(K.right_VG.abs()<1); print('two signs (place, and speed or brightness within 1 mag)',ok2.sum(),'without the second',(~ok2).sum()); both=(K.right_rate<1.5)&(K.right_VG.abs()<1); print('all three',both.sum()); print(K[~ok2][['denomination','really','nobs','right_sep_med','right_sep_max','right_rate','right_VG','named_VG']].round(2).to_string()); print('last transits off by more than 5 arcsec (mixed sources)',(K.right_sep_max>5).sum()); print(K[K.right_sep_max>5][['denomination','really','nobs','right_sep_med','right_sep_max']].round(1).to_string()); d['second_sign']=ok2.reindex(d.index); d.to_csv(D+'wrong_names2.csv')
if __name__=='__main__': main() if sys.argv[1]=='run' else read()
