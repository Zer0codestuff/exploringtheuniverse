"""Proposal 2, forecast: Gaia photometry and parameters of every star with a DR4 orbit (parallax > 1.25 mas, significance > 15) from the bulk GaiaSource files, few columns, nothing else kept. -> data/dynamics/cut/hosts.parquet"""
import sys,os,time,concurrent.futures as cf,multiprocessing as mp,numpy as np,pandas as pd,pyarrow.parquet as pq
sys.path.insert(0,'programs/allsky');import remote
D='data/dynamics/cut/';C=['source_id','phot_g_mean_mag','bp_rp','teff','logg','mh','ag','ebpminrp'];OUT='hosts.parquet'
if os.environ.get('MD'):C=['source_id','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','b','ipd_frac_multi_peak','radial_velocity','radial_velocity_error'];OUT='md_gaia.parquet'      # second pass: red dwarf hosts only, more columns
def one(a):
    k,s=a
    for t in range(3):
        try:
            f,p=remote.footer(remote.CDN+k,s,1<<19)
            for x,y in remote.spans(p.metadata,set(C),range(p.metadata.num_row_groups),1<<16):f.add(x,remote.rng(remote.CDN+k,x,y))
            T=pq.ParquetFile(f).read(columns=C,use_threads=False);i=T['source_id'].to_numpy();j=np.minimum(np.searchsorted(IDS,i),len(IDS)-1);return T.filter(__import__('pyarrow').array(IDS[j]==i)).to_pandas()
        except Exception as e:err=repr(e)[:200]
    print('FAILED',k,err,flush=True);return None
def init(i):
    global IDS;IDS=i
def batch(L):
    with cf.ThreadPoolExecutor(3) as ex:return [x for x in ex.map(one,L) if x is not None]
if __name__=='__main__':
    o=pd.read_parquet('data/dynamics/third/orbits.parquet',columns=['source_id','parallax','significance']);ids=np.unique(o.source_id[(o.parallax>1.25)&(o.significance>15)].values)
    if os.environ.get('MD'):h=pd.read_parquet(D+'hosts.parquet').merge(o.sort_values('significance',ascending=False).drop_duplicates('source_id'),on='source_id');ids=np.unique(h.source_id[(h.phot_g_mean_mag+5*np.log10(h.parallax)-10).between(7.5,12.5)].values)
    if os.environ.get('MD')=='2':      # third pass: second samples (red dwarfs of lower significance; K dwarfs of significance 20 to 40)
        OUT='md2_gaia.parquet';o=pd.read_parquet('data/dynamics/third/orbits.parquet',columns=['source_id','parallax','parallax_error','significance']).sort_values('significance',ascending=False).drop_duplicates('source_id');q=o.parallax/o.parallax_error;x=pd.read_parquet(D+'hosts.parquet',columns=['source_id','phot_g_mean_mag']).merge(o,on='source_id');k=(x.phot_g_mean_mag+5*np.log10(x.parallax)-10).between(6.1,8.3)&x.significance.between(20,40)&(x.parallax/x.parallax_error>50);ids=np.unique(np.r_[o.source_id[(q>30)&(o.parallax>1.5)&o.significance.between(8,15)].values,x.source_id[k].values])
    print('orbits',len(ids),flush=True)
    F=pd.read_parquet('data/allsky/files_gs.parquet');F=F[F.key.str.contains('/data/')&F.key.str.endswith('.parquet')];L=list(zip(F.key,F['size']));t0=time.time();R=[]
    with mp.get_context('spawn').Pool(3,initializer=init,initargs=(ids,),maxtasksperchild=20) as p:
        for i,r in enumerate(p.imap_unordered(batch,[L[j:j+9] for j in range(0,len(L),9)])):
            R+=r
            if i%25==24:print((i+1)*9,len(L),sum(map(len,R)),round(time.time()-t0),'s',flush=True)
    pd.concat(R,ignore_index=True).to_parquet(D+OUT);print('DONE',sum(map(len,R)))
