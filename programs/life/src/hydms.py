"""Goal 1: measured cross sections of DMS and DMDS (Sharpe et al. 2004, 298 K, 1 bar) from the open PICASO release (Zenodo 15299348) on the common grid."""
import sqlite3,io,numpy as np
def conv(t): o=io.BytesIO(t); o.seek(0); return np.load(o)
sqlite3.register_converter("array",conv); c=sqlite3.connect("file:data/life/jw/xsc/picaso.db?mode=ro",uri=True,detect_types=sqlite3.PARSE_DECLTYPES); q=c.cursor(); z=np.load("data/life/jw/op/CO2.npz"); nu=z["nu"].astype(float)
w=q.execute("select wavenumber_grid from header").fetchone()[0]; print(q.execute("select molecule,count(*),min(temperature),max(temperature),min(pressure),max(pressure) from molecular group by molecule").fetchall(),w[[0,-1]],len(w))
for m,(names) in dict(DMS=("DMS","C2H6S"),DMDS=("DMDS","C2H6S2")).items():
    for nm in names:
        R=q.execute("select temperature,pressure,opacity from molecular where molecule=?",(nm,)).fetchall()
        if not R: continue
        x=R[0][2]; print(m,nm,len(R),"same everywhere",all(np.allclose(r[2],x) for r in R[::50])); y=np.interp(nu,w,x) if w[1]>w[0] else np.interp(nu,w[::-1],x[::-1]); print("max %.2e at %.2f um; at 6-8 um %.2e"%(y.max(),1e4/nu[y.argmax()],y[(nu>1250)&(nu<1666)].max())); np.savez(f"data/life/jw/op/{m}.npz",T=z["T"],P=z["P"],nu=nu,x=np.broadcast_to(np.log10(np.maximum(y,1e-40)).astype(np.float32),(len(z["P"]),len(z["T"]),len(nu))),src="Zenodo 15299348")
