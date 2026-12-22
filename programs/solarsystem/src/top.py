import numpy as np,glob,duckdb,sys
r=[];O=[]
for f in sorted(glob.glob('data/solarsystem/ng/n*.npz')): z=np.load(f); r.append(z['rec']);O.append(z['O'])
r=np.concatenate(r);O=np.concatenate(O); rc=O[:,0]/(O[:,1]-7); k=np.isfinite(O[:,0]); r,O,rc=r[k],O[k],rc[k]
ph=duckdb.sql("select number,name,D,pV,tax,fam,class,sP,slat,TI from 'data/solarsystem/cat/phys.parquet'").df().drop_duplicates('number').set_index('number')
d4=duckdb.sql("select number_mp,spin_period from 'data/solarsystem/src/*.parquet' where number_mp>0").df().set_index('number_mp').spin_period
TH=float(sys.argv[1]) if len(sys.argv)>1 else 5
for j in range(3):
    c1=O[:,5+3*j]; n=O[:,1]; dc=O[:,0]-c1; s1=np.sqrt(np.maximum(1,c1/(n-8))); z=O[:,3+3*j]/(O[:,4+3*j]*s1)
    idx=np.argsort(-np.abs(np.nan_to_num(z)))
    print(f'=== A{j+1}'); 
    for i in idx:
        if abs(z[i])<TH: break
        num=int(r[i,1]); p=ph.loc[num] if num in ph.index else None
        print(f"{num} {p['name'] if p is not None else ''} a={r[i,4]:.3f} e={r[i,5]:.3f} H={r[i,6]:.2f} D={p.D if p is not None else np.nan} tax={p.tax if p is not None else ''} fam={p.fam if p is not None else ''} n={n[i]:.0f}/{r[i,2]:.0f} rchi2 {rc[i]:.2f}->{c1[i]/(n[i]-8):.2f} A={O[i,3+3*j]*1e-13:.2e}+-{O[i,4+3*j]*s1[i]*1e-13:.1e} z={z[i]:.1f} P={d4.get(num,np.nan):.2f} lit P={p.sP if p is not None else ''}")
