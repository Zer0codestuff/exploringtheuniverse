"""Risk list, close approach and mission objects among the DR4 solar system sources."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import duckdb,json,re,pandas as pd; from fetchneo import get,D
c=duckdb.connect(); F="read_parquet('data/solarsystem/src/*.parquet')"
if __name__=='__main__':
    print(c.execute(f"describe select * from {F}").df().column_name.tolist())
    s=c.execute(f"select * from {F}").df(); print(len(s),s.number_mp.isna().sum()); S={x['des']:x for x in json.load(open(D+'sentry.json'))}
    r=get('https://ssd-api.jpl.nasa.gov/cad.api',params={'date-min':'2026-12-23','date-max':'2200-01-01','dist-max':'0.05'}).json(); C={}
    for x in r['data']: C.setdefault(x[0],[]).append((x[3],float(x[4])))
    esa=set()
    for l in open(D+'esa.txt'):
        m=re.match(r'\s*(\d{4}[A-Z]{2}\d*|\d+)',l.split('|')[0].strip()) if '|' in l else None
        if m: d=m.group(1); esa.add(re.sub(r'^(\d{4})([A-Z]{2})',r'\1 \2',d) if not d.isdigit() else d)
    print('sentry',len(S),'esa',len(esa),'cad',len(C)); json.dump(dict(cad=C,esa=sorted(esa)),open(D+'risk.json','w'))
    SEN={k:v for k,v in S.items()}; n=set(s.number_mp.astype(int)); M={101955:'Bennu',99942:'Apophis',65803:'Didymos',162173:'Ryugu',25143:'Itokawa',3200:'Phaethon',433:'Eros',4179:'Toutatis',4660:'Nereus',98943:'Torifune (2001 CC21)',469219:'Kamooalewa',1566:'Icarus',1862:'Apollo',6489:'Golevka',410777:'2009 FD',153814:'2001 WN5',137108:'1999 AN10',35396:'1997 XF11',4581:'Asclepius',231937:'2001 FO32',52768:'1998 OR2',29075:'1950 DA',99907:'1989 VA',85989:'1999 JD6'}
    z=s.sort_values('n_observations').drop_duplicates('number_mp',keep='last').set_index('number_mp'); z.index=z.index.astype(int); g=lambda k:(int(z.loc[k].n_observations),int(z.loc[k].n_observations_fit),round(float(z.loc[k].arc_length),0)) if k in n else None
    print('Sentry objects with DR4 epochs:',[(k,SEN[k]['ip'],SEN[k]['ps_cum'],SEN[k]['range'],g(int(k))) for k in SEN if k.isdigit() and int(k) in n]); print('ESA with DR4:',[(k,g(int(k))) for k in esa if k.isdigit() and int(k) in n]); print('numbered in Sentry:',sorted(k for k in SEN if k.isdigit()),'numbered in ESA:',sorted(k for k in esa if k.isdigit()))
    print('missions and controls:'); [print('  ',k,v,g(k)) for k,v in M.items()]
    q=[(k,min(v,key=lambda a:a[1]),g(int(k))) for k,v in C.items() if k.isdigit() and int(k) in n]; q.sort(key=lambda a:a[1][1]); print('close approaches below 0.05 au until 2200, with DR4 epochs:',len(q)); [print('  ',a) for a in q[:15]]; pd.DataFrame([(a,b[0],b[1],*c_) for a,b,c_ in q],columns=['number','date','distance_au','observations','observations_fit','arc_days']).to_csv(D+'cad_dr4.csv',index=False)
    norm=lambda t:str(t).lower().replace(' ','').replace('_',''); den={norm(a):(a,int(b),int(e)) for a,b,e in zip(s.denomination,s.number_mp,s.n_observations)}; al=set(S)|esa; u=[(k,den[norm(k)],S.get(k,{}).get('ip')) for k in al if norm(k) in den]; print('risk objects found by designation:',u); print('unnumbered DR4 sources',int((s.number_mp<=0).sum()),s[s.number_mp<=0].denomination.head(5).tolist())
    from gdr4 import tap
    for q in ("select count(*) as n from gaiadr4.sso_source","select source_id,number_mp,denomination,n_observations from gaiadr4.sso_source where number_mp in (29075,101955,99942,410777) or lower(denomination) like '%1950%da%'","select count(*) as n,min(epoch_utc) as a,max(epoch_utc) as b from gaiafpr.sso_observation where number_mp=29075","select count(*) as n from gaiadr3.sso_observation where number_mp=29075"):
        try: print(q[:90],'->',tap.tap(q).to_dict('records'))
        except Exception as ex: print(q[:90],repr(ex)[:300])
