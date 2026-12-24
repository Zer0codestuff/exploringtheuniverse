"""Goal J: passages of Jupiter and Saturn through the two fields of view (commanded scanning law, 10 s steps, against the apparent place seen from Gaia)"""
import re,requests,fsspec,sys,numpy as np,pandas as pd,pyarrow.parquet as pq
from scipy.interpolate import CubicSpline
sys.path.insert(0,'programs/allsky')
D='data/dynamics/jup/';B='https://cdn.gea.esac.esa.int/Gaia/gdr4/Auxiliary/CommandedScanLaw/';C=173.144632674 # au/day
S={n:CubicSpline((d:=pd.read_parquet(D+n+'.parquet')).jd.values,d[['x','y','z']].values) for n in('gaia','jupiter','saturn')}
def place(n,jd):
    """apparent direction without aberration: planet at t minus light time, seen from Gaia at t (jd TDB)"""
    g=S['gaia'](jd);p=S[n](jd)-g
    for _ in range(3):p=S[n](jd-np.linalg.norm(p,axis=-1)/C)-g
    r=np.linalg.norm(p,axis=-1);u=p/r[...,None];return np.degrees(np.arctan2(u[...,1],u[...,0]))%360,np.degrees(np.arcsin(u[...,2])),r
if __name__=='__main__':
    import os;fs=fsspec.filesystem('http',block_size=2**22);L=re.findall(r'data/\S+?\.parquet',requests.get(B+'_data_file_sizes.txt').text);c=['jd_time','obmt_time','ra_fov1','dec_fov1','scan_angle_fov1','ra_fov2','dec_fov2','scan_angle_fov2'];o=[]
    for x in L:
        with fs.open(B+x) as h:d=pq.ParquetFile(h).read(columns=c).to_pandas()
        jd=d.jd_time.values+2455197.5
        for n in('jupiter','saturn'):
            k=np.arange(0,len(d),6);ra,de,r=[np.interp(jd,jd[k],np.unwrap(q,period=360) if i==0 else q) for i,q in enumerate(place(n,jd[k]))]
            for f in(1,2):
                th=np.radians(d[f'scan_angle_fov{f}'].values);dx=((ra-d[f'ra_fov{f}'].values+180)%360-180)*np.cos(np.radians(de));dy=de-d[f'dec_fov{f}'].values
                near=(abs(dx)<3)&(abs(dy)<3);al=dx*np.sin(th)+dy*np.cos(th);ac=dx*np.cos(th)-dy*np.sin(th) # position angle th from north through east
                i=np.flatnonzero(near[:-1]&near[1:]&(al[:-1]*al[1:]<=0)&(al[:-1]!=0));
                for j in i:
                    w=al[j]/(al[j]-al[j+1]);o.append(dict(planet=n,fov=f,jd=jd[j]+w*(jd[j+1]-jd[j]),obmt=d.obmt_time.values[j],ac=ac[j]+w*(ac[j+1]-ac[j]),scan=np.degrees(th[j]),ra=ra[j]%360,dec=de[j],dist=r[j]))
        print(x[-30:],len(o),flush=True)
    p=pd.DataFrame(o);p.to_parquet(D+'passages.parquet');q=p[abs(p.ac)<.75];print(q.groupby(['planet','fov']).agg(n=('ac','size'),inner=('ac',lambda v:(v.abs()<.36).sum())))
