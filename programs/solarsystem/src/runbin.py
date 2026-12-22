"""Production fit of one bin: runbin.py BIN. Writes data/solarsystem/fit/bXX.npz (checkpoint: skipped when present)."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
import traceback
MINT=12
def main(b,T,T1,H):
    out=f'data/solarsystem/fit/b{b:02d}.npz'
    if os.path.exists(out): return
    rec=[];tr=[];t0=time.time(); idn=T.ids-2000000
    n=0
    for s,m,q in objects(b):
        o=mk(T.eph,q); n+=1
        if o.nt<MINT: continue
        sv=np.array(m.sv); r=np.sqrt(sv[:3]@sv[:3]); a=1/(2/r-sv[3:]@sv[3:]/K.GMS); ecc=np.linalg.norm(np.cross(sv[3:],np.cross(sv[:3],sv[3:]))/K.GMS-sv[:3]/r)
        num=int(m.number_mp) if m.number_mp==m.number_mp else 0
        h=H.get(num,np.nan); 
        if not h==h: h=m.em if m.em==m.em else 17.
        sk=np.flatnonzero(idn==num); sk=int(sk[0]) if len(sk) and num>0 else -1
        TT=T1 if (a*(1-ecc)<1.6 or not a>0) else T
        try: f=solve(o,TT,sv,m.ep,h,skip=sk,free=())
        except Exception as ex: f=None
        if f is None: rec.append((s,num,o.nt,0,a,ecc,h,-1,*[np.nan]*8)); continue
        g=f['good']; r_=f['R']-f['ph']*f['P'][:,9]; z=r_/f['sg']
        rec.append((s,num,o.nt,g.sum(),a,ecc,h,np.sum(z[g]**2)/max(1,g.sum()-7),f['ph'],T.t0+TT.h*f['k0'],*f['x'],*f['v']))
        # per transit: source index, R (raw residual at the ballistic orbit), sigma, 10 partials, geometry(7), n ccd, good, mag, transit id
        gm=np.array([o.g[o.ts[i]] for i in range(o.nt)])
        tr.append((np.full(o.nt,len(rec)-1,np.int32),f['R'],f['sg'],f['P'],f['geo'],f['nu'],g,gm,o.tid))
        if n%2000==0: print(b,n,round(time.time()-t0),flush=True)
    np.savez(out+'.tmp.npz',rec=np.array(rec),ix=np.concatenate([t[0] for t in tr]),R=np.concatenate([t[1] for t in tr]),sg=np.concatenate([t[2] for t in tr]).astype('f4'),
        P=np.concatenate([t[3] for t in tr]).astype('f4'),geo=np.concatenate([t[4] for t in tr]),nu=np.concatenate([t[5] for t in tr]).astype('i1'),good=np.concatenate([t[6] for t in tr]),
        g=np.concatenate([t[7] for t in tr]).astype('f4'),tid=np.concatenate([t[8] for t in tr]))
    os.rename(out+'.tmp.npz',out); print('bin',b,'done',len(rec),round(time.time()-t0),flush=True)
if __name__=='__main__':
    os.makedirs('data/solarsystem/fit',exist_ok=True)
    k,nw=int(sys.argv[1]),int(sys.argv[2]); T=Tab(8.); T1=Tab(1.)
    ph=duckdb.sql("select number,H from 'data/solarsystem/cat/phys.parquet' where H is not null").fetchnumpy(); H=dict(zip(ph['number'].astype(int),ph['H']))
    for b in range(20):
        if b%nw==k: main(b,T,T1,H)
