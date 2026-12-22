"""Overluminosity of the 93 DPAC exoplanet candidate hosts with M1 <= 0.1 Msun (13 with M1 < 0.0716), 2MASS + WISE from IRSA at epoch-corrected positions -> out/dpac93.parquet / .csv"""
import sys; sys.path.insert(0,'programs/planets/src'); import requests, io, time; from ucdlum import *; from concurrent.futures import ThreadPoolExecutor
F=O+'dpac93p.parquet'
def irsa(q):
    for k in range(5):
        try:
            r=requests.get('https://irsa.ipac.caltech.edu/TAP/sync',params=dict(QUERY=q,FORMAT='csv'),timeout=90); return pd.read_csv(io.StringIO(r.text))
        except Exception: time.sleep(3*2**k)
def go(r):
    o=dict(source_id=r.source_id)
    for n,t,y,cols in (('t','fp_psc',2000.0,'j_m,j_msigcom,h_m,k_m,k_msigcom,ph_qual'),('w','allwise_p3as_psd',2010.5,'w1mpro,w2mpro,cc_flags')):
        a=r.ra+(y-2017.5)*r.pmra/3.6e6/np.cos(np.radians(r.dec)); d=r.dec+(y-2017.5)*r.pmdec/3.6e6; x=irsa(f"select ra,dec,{cols} from {t} where contains(point('ICRS',ra,dec),circle('ICRS',{a},{d},{3/3600}))=1")
        if x is not None and len(x): x['sep']=np.hypot((x.ra-a)*np.cos(np.radians(d)),x.dec-d)*3600; z=x.sort_values('sep').iloc[0]; o.update({k:z[k] for k in cols.split(',')}); o['sep_'+n]=z.sep; o['n_'+n]=len(x)
    return o
if not os.path.exists(F):
    g=pd.read_parquet(O+'dpac93g.parquet')
    with ThreadPoolExecutor(6) as ex: p=pd.DataFrame(list(ex.map(go,g.itertuples())))
    p['cc_flags']=p.cc_flags.astype(str) if 'cc_flags' in p else ''; p['ph_qual']=p.ph_qual.astype(str); g.merge(p,on='source_id').to_parquet(F)
p=pd.read_parquet(F).set_index('source_id'); m=pd.read_parquet(O+'dpac93m.parquet').set_index('source_id'); p=p.join(m[['m1','m2_lower','m2_upper','exoplanet_candidate_hrd_proba','lowmass_candidate_hrd_proba']]); p['G']=p.phot_g_mean_mag; dm=5*np.log10(p.parallax)-10; p['MG']=p.G+dm; p['MK']=p.k_m+dm; p['d']=1000/p.parallax; p['dmerr']=2.17*p.parallax_error/p.parallax
g,D=run(); L=pd.read_parquet(O+'ucd_lum.parquet'); g['sp']=L.sp; ref=~g.known&(g.RUWE.fillna(1)<1.4)&~g.young; g['dm']=5*np.log10(g.plx)-10
C=lambda t,G,J,H,K,W1,W2: np.column_stack([(t[G]-t[J])/.15,(t[J]-t[K])/.12]); A=C(g,'G','Jmag','Hmag','Ksmag',0,0); B=C(p,'G','j_m','h_m','k_m',0,0); ok=ref&np.isfinite(A).all(1); out={}
def nn(X,Y,x,z,self=None):
    d=np.sqrt(((X-x)**2).sum(1)); d[d==0]=99; k=np.argsort(d)[:25]; r=Y[k]; md=np.median(r); return md-z, 1.4826*np.median(abs(r-md)), d[k].max()
for b,q,r in (('G','G','G'),('H','Hmag','h_m'),('K','Ksmag','k_m')):
    Y=(g[q]+g.dm)[ok].values; X=A[ok.values]; v=[nn(X,Y,x,z) if np.isfinite(x).all() and np.isfinite(z) else (np.nan,)*3 for x,z in zip(B,(p[r]+dm).values)]; out['o'+b],out['s'+b],out['dist'+b]=zip(*v); u=np.array([nn(X,Y,x,z)[0] for x,z in zip(X,Y)]); print(b,'sample scatter mad %.3f p90 %.2f p95 %.2f share > .45: %.3f'%(1.4826*np.median(abs(u-np.median(u))),*np.percentile(u,[90,95]),(u>.45).mean())); g.loc[ok,'o'+b]=u
for k,v in out.items(): p[k]=np.array(v,float)
p['over']=p[['oG','oH','oK']].median(axis=1); g['o3']=g[['oG','oH','oK']].median(axis=1); p['sheet']=p.index.map(g.sheet); bd=p.m1<.0716; print('no 2MASS',p.j_m.isna().sum()); g[['o3','core','known','young']].to_parquet(O+'ucd_o3.parquet')
for n,s in (('all',p),('BD',p[bd]),('VLM',p[~bd]),('d<40',p[p.d<40]),('d>40',p[p.d>40])): t=s.over.dropna(); print(f'{n}: {len(s)} tested {len(t)} over>.45 {(t>.45).sum()} ({(t>.45).mean():.2f}) median {t.median():.2f}')
sg=g[ok].o3; print('sample over>.45',(sg>.45).mean(),len(sg)); p.reset_index().to_parquet(O+'dpac93.parquet'); p.to_csv(O+'dpac93.csv'); print(np.histogram(p.over.dropna(),np.arange(-1,2.01,.15))); print(np.histogram(sg.dropna(),np.arange(-1,2.01,.15)))
print(p[bd].sort_values('over')[['sheet','G','d','MG','MK','m2_lower','exoplanet_candidate_hrd_proba','oG','oH','oK','over','sG','distG','sep_t','n_t']].round(2).to_string()); print(p[~bd].sort_values('over')[['G','d','MG','MK','m1','m2_lower','exoplanet_candidate_hrd_proba','oG','oH','oK','over','sG','dmerr','sep_t']].round(3).to_string())
