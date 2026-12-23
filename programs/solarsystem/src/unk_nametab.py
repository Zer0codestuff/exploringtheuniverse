"""Tables of the node on wrong names: wrong_names.csv (one row per DR4 source), moon_transits.csv (one row per transit)."""
import re,json,numpy as np,pandas as pd; D='data/solarsystem/unk/'; N='nodes/gaia-dr4-wrong-asteroid-names/'; K=lambda x:re.sub(' ','',x).upper()
exec(re.search(r'MN=\{.*?\}',open('programs/solarsystem/src/unk_wrong.py').read()).group(0)); MN.update({718:'Prospero',719:'Setebos',613:'Telesto',614:'Calypso'})
w=pd.read_csv(D+'wrong_names.csv'); w=w[~w.denomination.isin(['2016 fr14','1997 rn7'])].set_index('source_id'); C=json.load(open(D+'name2.json')); A=json.load(open(D+'alias.json')); q=pd.read_parquet(D+'src.parquet'); own=dict(zip(q.denomination.map(K),q.source_id)); num=dict(zip(q.number_mp,q.source_id))
v=pd.read_parquet(D+'vel_unnum.parquet'); v=v[v.source_id.isin(w.index)]; o=pd.read_parquet(D+'unnum.parquet',columns=['source_id','transit_id','epoch','ra','dec','g_mag']); o=o[o.source_id.isin(w.index)]; O={s:g.groupby('transit_id').agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean'),g=('g_mag','mean')).sort_values('t') for s,g in o.groupby('source_id')}
m=pd.read_csv(D+'moon_transits.csv'); m['moon']=m.moon.map(MN); assert m.moon.notna().all(); sn={x[0]:x[1] for x in json.load(open(D+'sentry_des.json'))} if 0 else {}
S=json.load(open(__import__('glob').glob('data/solarsystem/**/sentry.json',recursive=True)[0])); S=S if isinstance(S,list) else S['data']; S={K(x['des']) for x in S}
def fix(t,h):
    'JPL was asked at the TCB reading taken as TT; Gaia time is TCB, 18 to 20 s ahead: move the place back along the motion'
    z=1.550505e-8*(2455197.5+t-2443144.5)*24; return [h[0]-h[2]*z/3600/np.cos(np.radians(h[1])),h[1]-h[3]*z/3600]+list(h[2:])
R=[]
for s,x in w.iterrows():
    g=O[s]; r=dict(source_id=s,name_in_dr4=x.denomination.upper().replace('  ',' '),n_observations=int(x.nobs),n_transits=len(g),kind={'another asteroid':'asteroid','moon of a planet':'moon'}.get(x.kind,'unknown'),right_body=x.really if isinstance(x.really,str) else '',right_body_dr4_source='',jd_tcb=2455197.5+g.t.iloc[0],ra=g.ra.iloc[0],dec=g.dec.iloc[0])
    if r['kind']=='moon': k=m[m.source_id==s]; r['right_body']=' + '.join(k.moon.drop_duplicates()); r['worst_place_right']=k.sep.max(); vr=(k.V-k.g).median()
    if r['kind']=='asteroid':
        z=x.really; k=z[1:z.index(')')] if z.startswith('(') else z; al=[K(a) for a in A[k]['alt']]+[K(k)]; h=[own[a] for a in al if a in own]+([num[int(k)]] if k.isdigit() and int(k) in num else []); r['right_body_dr4_source']=str(h[0]) if h else ''
    vt=v[v.source_id==s]
    for k in ('named','right'):
        c=C.get(f'{s}|{k}')
        if not c or not c['o']: continue
        d=[];V=[];Z=[]
        for i,(t,h) in enumerate(zip(c['t'],c['o'])):
            h=fix(t,h); p=g.iloc[(g.t-t).abs().argmin()]; d.append(np.hypot((h[0]-p.ra)*np.cos(np.radians(p.dec)),h[1]-p.dec)*3600)
            if h[4] is not None and p.g==p.g: V.append(h[4]-p.g)
            if len(vt):
                y=vt.iloc[(vt.t-t).abs().argmin()]
                if abs(y.t-t)<.01 and (r['kind']!='moon' or k=='named' or d[-1]<1): Z.append((max(y.rms,2)/y['dt']*np.sqrt(12/y.n)*3.6,y.val,h[2]*np.sin(y.pa)+h[3]*np.cos(y.pa)))
        r[f'place_{k}']=d[0]; r[f'V_minus_G_{k}']=np.median(V) if V else np.nan
        if k=='right' and r['kind']=='asteroid': r['worst_place_right']=max(d)
        if k=='named' and c['o'][0][4] is not None: r['V_named']=c['o'][0][4]
        if Z: b=min(Z); r['speed_error']=b[0]; r['speed_gaia']=b[1]; r[f'speed_{k}']=b[2]
    if r['kind']=='moon': r['V_minus_G_right']=vr; r['place_right']=m[m.source_id==s].sort_values('t').sep.iloc[0]
    r['on_risk_list']=K(x.denomination) in S; tol=max(1.5,4*r.get('speed_error',np.nan)); f=lambda k:abs(r.get(f'speed_{k}',np.nan)-r.get('speed_gaia',np.nan))<tol
    r['speed_fits_right']=f('right') if 'speed_right' in r else ''; r['speed_fits_named']=f('named') if 'speed_named' in r else ''; b=r.get('V_minus_G_right',np.nan); r['brightness_fits_right']=abs(b)<1 if b==b else ''
    R.append(r)
d=pd.DataFrame(R).sort_values(['kind','source_id']); X=pd.read_csv(D+'name_stars.csv',dtype={'star_id':str}); X=X[(X.star_sep<.2)&(X.speed.abs()<2)] if __import__('os').path.exists(D+'name_stars.csv') else None
if X is not None:
    for s,z in X.groupby('source_id'):
        i=d.index[d.source_id==s][0]; d.loc[i,'kind']='star'; d.loc[i,'right_body']='Gaia DR4 '+' + '.join(dict.fromkeys(a for a in z.star_id.astype(str))); d.loc[i,['right_body_dr4_source']]=''; d.loc[i,['place_right','worst_place_right']]=z.star_sep.max(); d.loc[i,'speed_right']=0; d.loc[i,'V_minus_G_right']=np.nan; d.loc[i,'brightness_fits_right']=''; d.loc[i,'speed_gaia']=z.speed.iloc[0]; d.loc[i,'speed_fits_right']=True
nm=(d.speed_fits_right.astype(str)=='')&(d.brightness_fits_right.astype(str)==''); good=(d.speed_fits_right==True)|(d.brightness_fits_right==True); d['signs']=np.where(d.kind=='unknown','name wrong, body unknown',np.where(good,'place and speed or brightness',np.where(nm,'place only, speed not measurable',np.where(d.kind=='moon','place only, disc too large for the speed','place only, speed does not fit')))); d.loc[(d.kind=='moon')&(d.n_transits>1)&~good,'signs']='place at several transits'
c=['source_id','name_in_dr4','kind','signs','right_body','right_body_dr4_source','n_observations','n_transits','jd_tcb','ra','dec','place_right','worst_place_right','place_named','speed_gaia','speed_error','speed_right','speed_named','speed_fits_right','speed_fits_named','V_minus_G_right','V_minus_G_named','brightness_fits_right','V_named','on_risk_list']; d=d[c]
d.round({'jd_tcb':6,'ra':7,'dec':7,'place_right':3,'worst_place_right':3,'place_named':1,'speed_gaia':2,'speed_error':2,'speed_right':2,'speed_named':2,'V_minus_G_right':2,'V_minus_G_named':2,'V_named':2}).to_csv(N+'wrong_names.csv',index=False)
m.assign(name_in_dr4=m.name.str.upper(),jd_tcb=m.t+2455197.5)[['source_id','name_in_dr4','transit_id','jd_tcb','ra','dec','n','g','moon','sep','V']].rename(columns={'n':'n_observations','sep':'place_difference_arcsec','V':'V_jpl','g':'G_gaia'}).sort_values(['source_id','jd_tcb']).round({'jd_tcb':6,'ra':7,'dec':7,'place_difference_arcsec':3,'G_gaia':2}).to_csv(N+'moon_transits.csv',index=False)
print(d.groupby(['kind','signs']).size()); k=d[d.kind.isin(['asteroid','moon'])]; print(d.groupby('kind').agg(n=('n_observations','size'),obs=('n_observations','sum'))); a=d[d.kind=='asteroid']
print('worst place of right asteroid: median',a.worst_place_right.median(),'95%',a.worst_place_right.quantile(.95),'max',a.worst_place_right.max(),'; named asteroid place: median',k.place_named.median(),'below 5 arcsec',(k.place_named<5).sum(),'below 60',(k.place_named<60).sum())
t=k[k.speed_fits_right!='']; print('speed measured',len(t),'fits right',(t.speed_fits_right==True).sum(),'fits named',(t.speed_fits_named==True).sum()); u=k[k.brightness_fits_right!='']; print('brightness',len(u),'fits right',(u.brightness_fits_right==True).sum(),'named within 1',(u.V_minus_G_named.abs()<1).sum(),'named median',u.V_minus_G_named.median())
sg=(k.speed_fits_right==True)|(k.brightness_fits_right==True); print('second sign',sg.sum(),'of',len(k),'neither measured',((k.speed_fits_right=='')&(k.brightness_fits_right=='')).sum()); print(k[~sg&~((k.speed_fits_right=='')&(k.brightness_fits_right==''))][['name_in_dr4','right_body','n_observations','place_right','worst_place_right','place_named','speed_gaia','speed_error','speed_right','speed_named','V_minus_G_right']].to_string())
print(k[k.brightness_fits_right==False][['name_in_dr4','right_body','V_minus_G_right','speed_fits_right']].to_string()); print('own source',(a.right_body_dr4_source!='').sum(),'named fits <60 arcsec'); print(k[k.place_named<60][['name_in_dr4','right_body','place_right','place_named','speed_fits_right','speed_fits_named','V_minus_G_named','V_minus_G_right']].to_string())
