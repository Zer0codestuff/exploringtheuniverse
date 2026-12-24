"""Third stars from the bulk Parquet on the CDN (archive TAP overloaded). thirdbulk.py orbits | bright | near <tag> <targets.parquet>
orbits: all DR4 two-body orbits, few columns. bright: 5% of the single stars above 1.25 kpc parallax plus all hot bright stars, from GaiaSource.
near: every AllSourceAstrometry entry inside the cones (targets need k, ra, dec, rad in degrees). Resumable per file. Prints file counts only."""
import re,os,sys,time,requests,numpy as np,pandas as pd,fsspec,pyarrow.parquet as pq,pyarrow as pa
from concurrent.futures import ThreadPoolExecutor
from scipy.spatial import cKDTree
B='https://cdn.gea.esac.esa.int/Gaia/gdr4/';D='data/dynamics/third/';fs=fsspec.filesystem('http',block_size=2**21);pa.set_cpu_count(2)
uv=lambda ra,de:np.c_[np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))]
def files(p):return re.findall(r'data/\S+?\.parquet',requests.get(B+p+'/_data_file_sizes.txt',timeout=60).text)
def run(p,cols,fn,out,th):
    os.makedirs(D+out,exist_ok=True);L=files(p);t0=time.time();todo=[x for x in L if not os.path.exists(D+out+'/'+x.split('/')[-1])];print(p,len(L),'files, to do',len(todo),flush=True);n=[0]
    def one(x):
        for a in range(7):
            try:
                with fs.open(B+p+'/'+x,cache_type='readahead') as h:
                    f=pq.ParquetFile(h);O=[]
                    for r in range(f.metadata.num_row_groups):
                        for b in f.iter_batches(400000,row_groups=[r],columns=cols,use_threads=False):
                            y=fn(b.to_pandas());
                            if len(y):O.append(y)
                y=pd.concat(O) if O else pd.DataFrame(columns=cols);q=D+out+'/'+x.split('/')[-1];y.to_parquet(q+'.tmp');os.rename(q+'.tmp',q);n[0]+=1
                if n[0]%50==0:print(n[0],'of',len(todo),round((time.time()-t0)/60,1),'min',flush=True)
                return
            except Exception as e:err=repr(e)[:150];time.sleep(3*2**a)
        print('FAILED',x,err,flush=True)
    with ThreadPoolExecutor(th) as E:list(E.map(one,todo))
    print('done',round((time.time()-t0)/60,1),'min; missing',sum(not os.path.exists(D+out+'/'+x.split('/')[-1]) for x in L),flush=True)
if __name__=='__main__':
    m=sys.argv[1]
    if m=='orbits':
        c=['source_id','solution_type','ra','dec','parallax','parallax_error','pmra','pmra_error','pmdec','pmdec_error','period','period_error','eccentricity','eccentricity_error','semi_major_axis','a_thiele_innes','b_thiele_innes','f_thiele_innes','g_thiele_innes','significance','ref_flux_g','tuwe']
        run('Non-single_stars/NssTwoBodyOrbit',c,lambda d:d[(d.parallax>.5)&d.period.between(50,4000)],'orb',8)
    if m=='bright':
        c=['source_id','ra','dec','parallax','parallax_error','pmra','pmra_error','pmdec','pmdec_error','phot_g_mean_mag','bp_rp','ruwe','b']
        def f(d):
            MG=d.phot_g_mean_mag+5*np.log10(d.parallax.clip(lower=1e-3)/100);s=(d.parallax>.8)&(d.phot_g_mean_mag<17)&(d.ruwe<1.2)&((d.source_id//32)%20==7);h=(d.parallax>1.2)&(d.phot_g_mean_mag<10.5)&(MG<1.5)&(d.bp_rp<.6);return d[s|h].assign(hot=h[s|h])
        run('GaiaSource',c,f,'bright',6)
    if m=='near':
        t=pd.read_parquet(sys.argv[3]);T=uv(t.ra,t.dec);R=2*np.sin(np.radians(t.rad.values)/2);tr=cKDTree(T);rm=R.max();c=['source_id','ra','dec','parallax','parallax_error','pmra','pmra_error','pmdec','pmdec_error','raw_g_mean_mag','ruwe','astrometric_params']
        lv=np.digitize(R,np.quantile(R,[.5,.8,.95,.99]));trees=[(cKDTree(T[lv==j]),np.flatnonzero(lv==j),R[lv==j].max()) for j in range(5) if (lv==j).any()]
        def f(d):
            d=d[d.parallax.notna()&(d.raw_g_mean_mag<20.6)]
            if not len(d):return d
            X=uv(d.ra.values,d.dec.values);O=[]
            for w,ix,r in trees:
                h=cKDTree(X).sparse_distance_matrix(w,r,output_type='coo_matrix') if len(X)<3e4 else None
                if h is None:
                    c0=X.mean(0);c0/=np.linalg.norm(c0);rr=np.linalg.norm(X-c0,axis=1).max()+r;j=np.array(w.query_ball_point(c0,rr),int)
                    if not len(j):continue
                    h=cKDTree(X).sparse_distance_matrix(cKDTree(w.data[j]),r,output_type='coo_matrix');col=j[h.col]
                else:col=h.col
                k=h.data<=R[ix[col]];O.append(d.iloc[h.row[k]].assign(k=t.k.values[ix[col[k]]]))
            return pd.concat(O) if O else d.iloc[:0]
        run('All-source/AllSourceAstrometry',c,f,'near_'+sys.argv[2],6)
