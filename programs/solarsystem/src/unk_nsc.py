"""NOIRLab Source Catalog DR2 (public query service of the Astro Data Lab, anonymous). exposures(): list of exposures; near(ra,dec,r,m0,m1): single measurements. As a program: predicted places of the linked objects A to G written first (decam/pred_nsc.csv), then the nearest measurements within 15 arcsec."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import requests,io,os,time,hashlib,numpy as np,pandas as pd; D='data/solarsystem/unk/'; C=D+'decam/nsc/'; os.makedirs(C,exist_ok=True); TT=69.184/86400
def sql(q,to=280):
    f=C+hashlib.md5(q.encode()).hexdigest()+'.csv'
    if not os.path.exists(f):
        for k in range(4):
            try:
                r=requests.get('https://datalab.noirlab.edu/query/query',params=dict(sql=q,ofmt='csv',**{'async':'False'}),headers={'X-DL-AuthToken':'anonymous.0.0.anon_access'},timeout=to)
                if r.ok and ',' in r.text[:300]: open(f,'w').write(r.text); break
                print(r.status_code,r.text[:150],flush=True)
            except requests.RequestException as e: print(type(e).__name__,flush=True)
            time.sleep(5*(k+1))
        else: return None
    return pd.read_csv(f)
def exposures():
    f=D+'decam/nsc_exp.parquet'
    if not os.path.exists(f):
        P=[sql(f"select exposure,instrument,mjd,filter,ra,dec,exptime,nmeas from nsc_dr2.exposure where mjd between {a} and {a+90}") for a in range(56100,58900,90)]; pd.concat(P).drop_duplicates('exposure').to_parquet(f)
    return pd.read_parquet(f)
def near(ra,dec,r,m0,m1,cols='measid,objectid,exposure,ccdnum,filter,mjd,ra,raerr,dec,decerr,mag_auto,magerr_auto,fwhm,flags,class_star'): return sql(f"select {cols} from nsc_dr2.meas where q3c_radial_query(ra,dec,{ra:.6f},{dec:.6f},{r:.6f}) and mjd between {m0:.5f} and {m1:.5f}")
if __name__=='__main__':
    import unk_ztf as Z,unk_link as L; x=exposures(); print(len(x),'exposures',x.mjd.min(),x.mjd.max()); x['t']=x.mjd-55197+x.exptime/2/86400+TT; x=x.sort_values('t').reset_index(drop=True); c=L.uv(x.ra.values,x.dec.values); T=np.arange(x.t.min()-1,x.t.max()+2,1.); P=[]
    for n in 'ABCDEFG':
        s=Z.load(n); H=Z.Hmag(s); ra,de,rr,RR,al,sg,el=Z.eph(s,T); u=L.uv(ra,de); w=np.stack([np.interp(x.t,T,u[:,j]) for j in range(3)],1); w/=np.linalg.norm(w,axis=1)[:,None]; G=np.interp(x.t,T,H+5*np.log10(rr*RR)+Z.phase(al)); k=np.flatnonzero(((w*c).sum(1)>np.cos(np.radians(1.1)))&(G<23.3))
        if len(k)==0: continue
        e=Z.eph(s,x.t.values[k],'W84'); P.append(pd.DataFrame(dict(name=n,exposure=x.exposure.values[k],mjd=x.mjd.values[k],filter=x['filter'].values[k],exptime=x.exptime.values[k],t=x.t.values[k],ra=e[0],dec=e[1],sig=e[5],G=H+5*np.log10(e[2]*e[3])+Z.phase(e[4]))))
    P=pd.concat(P); P.to_csv(D+'decam/pred_nsc.csv',index=False); print(P.groupby('name').size().to_dict(),flush=True); R=[]
    for p in P.itertuples():
        m=near(p.ra,p.dec,60/3600,p.mjd-.002,p.mjd+.002)
        if m is None or not len(m): print(p.name,p.exposure,p.filter,'nothing within 60 arcsec (between chips or not measured)',flush=True); continue
        m['dx']=(m.ra-p.ra)*np.cos(np.radians(p.dec))*3600; m['dy']=(m.dec-p.dec)*3600; m['sep']=np.hypot(m.dx,m.dy); m=m.sort_values('sep'); q=m.iloc[0]; R.append(dict(name=p.name,exposure=p.exposure,filter=p.filter,G=p.G,sig=p.sig,sep=q.sep,dx=q.dx,dy=q.dy,mag=q.mag_auto,n60=len(m),objectid=q.objectid,ra=q.ra,dec=q.dec,mjd=p.mjd)); print(p.name,p.exposure,p.filter,'G %.2f'%p.G,'sig %.2f'%p.sig,'| nearest %.2f arcsec (%.2f, %.2f) mag %.2f | in 60 arcsec %d'%(q.sep,q.dx,q.dy,q.mag_auto,len(m)),flush=True)
    pd.DataFrame(R).to_csv(D+'decam/nsc_objects.csv',index=False)
