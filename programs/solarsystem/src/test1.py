import sys; sys.path.insert(0,'programs/solarsystem/src')
import time
from fit import *
T=Tab(8.); T1=Tab(1.); n=0; t0=time.time(); chi=[]
for s,m,q in objects(0):
    o=mk(T.eph,q)
    if o.nt<15: continue
    H=q.g_mag.median()-5  # rough
    t1=time.time(); f=solve(o,T,np.array(m.sv),m.ep,H); dt=time.time()-t1
    if f is None: print(m.denomination,'FAIL',o.nt); continue
    r=(f['R']-f['ph']*f['P'][:,9]); g=f['good']; z=r/f['sg']
    print(f"{m.denomination:16s} G={q.g_mag.median():.1f} nt={o.nt} good={g.sum()} rchi2={np.sum(z[g]**2)/(g.sum()-7):.2f} rms={np.std(r[g]):.3f} medsig={np.median(f['sg']):.3f} it={f['it']} step={f['step']:.1e} t={dt:.3f}")
    n+=1
    if n>=40: break
