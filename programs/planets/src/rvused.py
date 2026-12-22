"""Radial velocity that the DR4 astrometric solution used (AllSourceAstrometry.rv_used_in_astrometry) for the white dwarf candidates, from the bulk parquet files by range request."""
import sys, urllib.request, re, pandas as pd; from datafusion import SessionContext, SessionConfig, col, lit; from datafusion.object_store import Http
H='https://cdn.gea.esac.esa.int'; B='Gaia/gdr4/All-source/AllSourceAstrometry/'; S=pd.read_csv('nodes/no-planets-around-white-dwarfs/data/stars.csv'); t=urllib.request.urlopen(f'https://gaia-dr4.eu-1.cdn77-storage.com/{B}_data_file_sizes.txt',timeout=60).read().decode(); print(t[:300]); F=re.findall(r'\S*AllSourceAstrometry_\w+\.parquet',t); print(len(F),F[:2])
c=SessionContext(SessionConfig().set('datafusion.execution.parquet.pushdown_filters','true')); c.register_object_store('https://',Http(H),'cdn.gea.esac.esa.int'); O=[]
for r in S.itertuples():
    h=r.source_id>>35; d='%x'%(h>>24)+''.join(str((h>>(2*k))&3) for k in range(11,-1,-1)); f=[x for x in F if d.startswith(re.search(r'region=(\w+)|AllSourceAstrometry_([0-9a-f]+)_',x).group(1) or re.search(r'AllSourceAstrometry_([0-9a-f]+)_',x).group(1))]
    for x in f:
        x=re.search(r'AllSourceAstrometry_([0-9a-f]+)_(\d+)_(\d+)\.parquet',x); u=f'{H}/{B}data/region={x.group(1)}/sector_{x.group(2)}/{x.group(0)}'
        try: q=c.read_parquet(u).filter(col('source_id')==lit(int(r.source_id))).select('source_id','rv_used_in_astrometry','parallax','pmra','pmdec','ruwe','astrometric_params','astrometric_excess_noise','blended').to_pandas()
        except Exception as e: print(u[-60:],str(e)[:100]); continue
        if len(q): O.append(q.assign(name=r.name if hasattr(r,'name') else '')); break
    print(r.name,len(f),q.round(3).values.tolist() if len(f) else '',flush=True)
