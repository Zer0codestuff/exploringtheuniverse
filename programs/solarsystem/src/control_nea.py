"""Positive control: near-Earth asteroids with JPL A2 and enough Gaia transits."""
import sys,json; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
j=json.load(open('data/solarsystem/cat/jplA2.json')); f=j['fields']; J={}
for r in j['data']:
    d=dict(zip(f,r)); 
    if d['pdes'].isdigit() and d['A2_sigma']: J[int(d['pdes'])]=(d['name'],float(d['A2']),float(d['A2_sigma']),float(d['H']),float(d['a']),float(d['e']))
c=duckdb.connect()
s=c.execute("select source_id,number_mp,n_observations_fit n,regexp_extract(filename,'_(\\d\\d)_001',1)::int b from read_parquet('data/solarsystem/src/*.parquet',filename=true) where h_state_vector is not null and n_observations_fit>60").df()
s=s[s.number_mp.isin(J)].sort_values('n',ascending=False); print(len(s))
T1=Tab(1.); out=[]
for b in sorted(s.b.unique()):
    for sid,m,q in objects(b,ids=s.source_id[s.b==b].tolist()):
        o=mk(T1.eph,q); num=int(m.number_mp); nm,A2,sA,H,a,e=J[num]
        if o.nt<10: continue
        f0=solve(o,T1,np.array(m.sv),m.ep,H); f1=solve(o,T1,np.array(m.sv),m.ep,H,free=(7,))
        if f0 is None or f1 is None: print(num,nm,'fail',o.nt); continue
        def x2(f): g=f['good']; z=(f['R']-f['ph']*f['P'][:,9])/f['sg']; return (z[g]**2).sum(),g.sum()
        c0,n0=x2(f0); c1,n1=x2(f1); sc=max(1,np.sqrt(c1/(n1-8))); sg=np.sqrt(f1['cov'][6,6])*sc
        out.append((num,nm,A2,sA,f1['ng'][1],sg,o.nt,c0/(n0-7),c1/(n1-8))); print(f"{num} {nm} a={a} e={e} H={H} nt={o.nt} ngood={n0},{n1} JPL A2={A2:.2e}+-{sA:.1e} Gaia A2={f1['ng'][1]:.2e}+-{sg:.1e} pull={(f1['ng'][1]-A2)/np.hypot(sg,sA):.2f} rchi2 {c0/(n0-7):.2f}->{c1/(n1-8):.2f}",flush=True)
x=np.array([(o[2],o[3],o[4],o[5]) for o in out]); np.save('data/solarsystem/control_nea.npy',x)
w=1/(x[:,1]**2+x[:,3]**2); print('n',len(x),'slope Gaia/JPL',(x[:,2]*x[:,0]/x[:,3]**2).sum()/(x[:,0]**2/x[:,3]**2).sum(),'+-',(x[:,0]**2/x[:,3]**2).sum()**-.5,'pull rms',np.std((x[:,2]-x[:,0])*w**.5),1.48*np.median(abs((x[:,2]-x[:,0])*w**.5)))
