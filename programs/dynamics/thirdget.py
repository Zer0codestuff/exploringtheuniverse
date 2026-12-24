"""Neighbours of dark-companion binaries and their controls from gaiadr4.all_source_astrometry, by cone upload. thirdget.py samples | cones <group> [threads]
Groups: gams (all dark companions), ord (ordinary double stars), sing (single stars near the heavy ones), bstar. Files data/dynamics/third/. Never prints a companion."""
import sys,io,os,time,glob,numpy as np,pandas as pd,requests
from concurrent.futures import ThreadPoolExecutor
from astropy.table import Table
sys.path[:0]=['.','programs/dynamics'];from gdr4.tap import tap,tap_async
D='data/dynamics/third/';URL='https://gea.esac.esa.int/tap-server/tap/sync'
def up(q,t,tries=6):
    b=io.BytesIO();Table.from_pandas(t).write(b,format='votable')
    for k in range(tries):
        try:
            r=requests.post(URL,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='2000000',UPLOAD='t,param:t1',QUERY=q),files={'t1':('t1.vot',b.getvalue())},timeout=600)
            if r.status_code==200 and not r.text.lstrip().startswith('<'):return pd.read_csv(io.StringIO(r.text),low_memory=False)
            err=f'{r.status_code} '+' '.join(r.text.split())[-300:]
        except requests.RequestException as x:err=repr(x)[:300]
        time.sleep(15*(k+1))
    raise RuntimeError(err)
G0="g.source_id,g.phot_g_mean_mag,g.bp_rp,g.b"
def samples():
    import thirdorigin as T
    d=T.d[['source_id','ra','dec','parallax_corrected','pmra','pmdec','m1','m2','P','eccentricity','p_dark_A','p_dark_B','phot_g_mean_mag','b','dist','significance','nss_solution_type']].rename(columns=dict(parallax_corrected='plx'))
    d.to_parquet(D+'gams.parquet');H=d[((d.p_dark_A>.5)|(d.p_dark_B>.5))&(d.m2.between(1.2,2.5)|(d.m2.between(.95,1.2)&(d.eccentricity>.25)))];print('heavy sample',len(H),'rule sizes 257+101')
    if not os.path.exists(D+'ord.parquet'):
        q="""SELECT n.source_id,n.solution_type,n.ra,n.dec,n.parallax,n.parallax_error,n.pmra,n.pmdec,n.period,n.eccentricity,n.significance,n.semi_major_axis,n.a_thiele_innes,n.b_thiele_innes,n.f_thiele_innes,n.g_thiele_innes,g.phot_g_mean_mag,g.bp_rp,g.b
FROM gaiadr4.nss_two_body_orbit AS n JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.parallax>0.8 AND n.period BETWEEN 100 AND 2000 AND MOD(g.random_index,12)=5"""
        o=tap_async(q);print('orbit rows',len(o),o.solution_type.value_counts().to_dict(),flush=True);o.to_parquet(D+'ordraw.parquet')
        A,B,F,G=[o[c+'_thiele_innes'] for c in 'abfg'];u=(A*A+B*B+F*F+G*G)/2;v=A*G-B*F;o['a0']=np.sqrt(u+np.sqrt((u*u-v*v).clip(lower=0))).fillna(o.semi_major_axis)
        o=o[o.a0.notna()].sort_values('significance',ascending=False).drop_duplicates('source_id');o['A']=o.a0/o.parallax/(o.period/365.25)**(2/3);o=o[~o.source_id.isin(d.source_id)&(o.significance>d.significance.quantile(.02))&o.A.between(.08,.4)]
        o['plx']=o.parallax;o['P']=o.period/365.25;o['dist']=1000/o.plx
        # same distances as the dark companions
        e=np.quantile(d.dist,np.linspace(0,1,13));e[0]=0;e[-1]=1e9;kk=np.digitize(o.dist,e);o=pd.concat([o[kk==i].sample(min(500,(kk==i).sum()),random_state=1) for i in range(1,13)]);o.reset_index(drop=True).to_parquet(D+'ord.parquet');print('ordinary',len(o))
    if not os.path.exists(D+'bstar.parquet'):
        q="SELECT source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp,b,ruwe FROM gaiadr4.gaia_source WHERE parallax BETWEEN 1.4 AND 20 AND phot_g_mean_mag<9.5 AND bp_rp<0.35 AND phot_g_mean_mag+5*LOG10(parallax/100)<1.2"
        o=tap_async(q);o['plx']=o.parallax;o['dist']=1000/o.plx;o.to_parquet(D+'bstar.parquet');print('hot bright stars',len(o),flush=True)
    if not os.path.exists(D+'sing.parquet'):
        t=H.copy();x=[]
        c=up(f"SELECT t.source_id,g.bp_rp FROM tap_upload.t AS t JOIN gaiadr4.gaia_source AS g ON g.source_id=t.source_id",t[['source_id']]);t=t.merge(c,on='source_id');t=t[t.bp_rp.notna()].reset_index(drop=True)
        u=t.rename(columns=dict(phot_g_mean_mag='gm',bp_rp='col'))[['source_id','ra','dec','plx','gm','col']].rename(columns=dict(source_id='tid'))
        for i in range(0,len(u),6):
            r=up("SELECT t.tid,g.source_id,g.ra,g.dec,g.parallax AS plx,g.pmra,g.pmdec,g.phot_g_mean_mag,g.bp_rp,g.b FROM tap_upload.t AS t JOIN gaiadr4.gaia_source AS g ON 1=CONTAINS(POINT(g.ra,g.dec),CIRCLE(t.ra,t.dec,2.0)) WHERE g.parallax BETWEEN 0.8*t.plx AND 1.25*t.plx AND g.phot_g_mean_mag BETWEEN t.gm-0.35 AND t.gm+0.35 AND g.bp_rp BETWEEN t.col-0.05 AND t.col+0.05 AND g.ruwe<1.2 AND g.parallax_over_error>15",u.iloc[i:i+6]);x.append(r.groupby('tid').apply(lambda z:z.sample(min(len(z),10),random_state=1),include_groups=False).reset_index(level=0));
            if i%60==0:print('single stars',i,sum(map(len,x)),flush=True)
        s=pd.concat(x).drop_duplicates('source_id');s['dist']=1000/s.plx;s.reset_index(drop=True).to_parquet(D+'sing.parquet');print('single',len(s))
SH=[(0,0)]+[(.35*np.cos(a),.35*np.sin(a)) for a in np.arange(8)*np.pi/4]
def cones(g,th):
    d=pd.read_parquet(D+g+'.parquet');d=d.sample(frac=1,random_state=3).reset_index(drop=True);o=[]
    for f,(x,y) in enumerate(SH):
        de=np.clip(d.dec+y,-89.9,89.9);o.append(pd.DataFrame(dict(k=np.arange(len(d))*10+f,ra=(d.ra+x/np.cos(np.radians(de)))%360,dec=de,rad=(1.05e4/d.dist+1)/3600)))
    c=pd.concat(o).sort_values('k').reset_index(drop=True);d.assign(k=np.arange(len(d)))[['k','source_id']].to_parquet(D+g+'_key.parquet');os.makedirs(D+'c_'+g,exist_ok=True);N=360
    q="""SELECT t.k,a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,a.pmra,a.pmra_error,a.pmdec,a.pmdec_error,a.raw_g_mean_mag,a.ruwe,a.astrometric_params,a.in_gaia_source,a.unreliable_astrometry
FROM tap_upload.t AS t JOIN gaiadr4.all_source_astrometry AS a ON 1=CONTAINS(POINT(a.ra,a.dec),CIRCLE(t.ra,t.dec,t.rad)) WHERE a.parallax IS NOT NULL AND a.raw_g_mean_mag<20.6"""
    def one(i):
        p=D+f'c_{g}/{i:05d}.parquet'
        if os.path.exists(p):return
        t0=time.time();r=up(q,c.iloc[i*N:(i+1)*N]);r.to_parquet(p+'.tmp');os.rename(p+'.tmp',p);print(g,i,len(r),round(time.time()-t0),'s',flush=True)
    n=-(-len(c)//N);print(g,len(d),'targets',n,'chunks',flush=True)
    with ThreadPoolExecutor(th) as E:
        for f in [E.submit(one,i) for i in range(n)]:
            try:f.result()
            except Exception as x:print('FAILED',repr(x)[:200],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='samples':samples()
    else:cones(sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 1)
