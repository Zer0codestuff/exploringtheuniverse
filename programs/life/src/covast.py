"""Search 4: is the parallax real? Epoch astrometry (local all-sky store): 5 parameters, against 5 + a free one-year ellipse (a hidden binary with a period near one year)."""
import sys, glob, json, os; sys.path.insert(0,"programs/allsky"); sys.path.insert(0,".")
import numpy as np, pandas as pd, pyarrow.parquet as pq, store
IX="data/life/store_index.parquet"
def index():
    if not os.path.exists(IX):
        o=[]
        for n in store.names():
            s=pq.read_metadata(f"{store.OUT}/src/{n}.parquet"); c=[s.row_group(0).column(q).path_in_schema for q in range(s.num_columns)].index("source_id")
            o.append((n,min(s.row_group(g).column(c).statistics.min for g in range(s.num_row_groups)),max(s.row_group(g).column(c).statistics.max for g in range(s.num_row_groups))))
        pd.DataFrame(o,columns=["n","a","b"]).to_parquet(IX)
    return pd.read_parquet(IX)
def epochs(sid):
    I=index(); 
    for n in I.n[(I.a<=sid)&(I.b>=sid)]:
        s=pq.read_table(f"{store.OUT}/src/{n}.parquet",columns=["source_id"])["source_id"].to_numpy(); k=np.nonzero(s==sid)[0]
        if len(k):
            d,src=store.load(n); a,b=d["o"][k[0]],d["o"][k[0]+1]; return pd.DataFrame({c:d[c][a:b] for c in("t","th","w","s","x","q","fw")})
def fit(X,y,e):
    A=X/e[:,None]; C=np.linalg.pinv(A.T@A); p=C@(A.T@(y/e)); r=y-X@p; return p,np.sqrt(np.diag(C)),r,((r/e)**2).sum()
def test(sid):
    d=epochs(sid); d=d[((d.q.values>>5)&3)==0]; e=np.hypot(d.s,.0)
    t,sn,cs=d.t.values,np.sin(d.th.values),np.cos(d.th.values); X=np.array([sn,cs,d.fw.values,t*sn,t*cs]).T; y=d.w.values.astype(float); j=0.03
    k=np.ones(len(y),bool)
    for _ in range(6):
        ee=np.hypot(e.values,j); p,s,r,c=fit(X[k],y[k],ee[k]); r=y-X@p; k=abs(r)<4*np.maximum(1.48*np.median(abs(r)),ee); j=np.sqrt(max(np.median(r[k]**2)/.455-np.median(e.values[k]**2),1e-4))
    ee=np.hypot(e.values,j); p,s,_,c5=fit(X[k],y[k],ee[k]); w=2*np.pi*t
    H=np.c_[X,np.array([np.sin(w)*sn,np.cos(w)*sn,np.sin(w)*cs,np.cos(w)*cs]).T]; q,sq,_,c9=fit(H[k],y[k],ee[k])
    out=dict(source_id=sid,n=int(k.sum()),jit=j,plx=p[2],e_plx=s[2],chi5=c5,dchi_year=c5-c9,plx_free=q[2],e_plx_free=sq[2])
    # parallax of each half of the mission
    for nm,h in(("h1",t<np.median(t)),("h2",t>=np.median(t))): a,b,_,_=fit(X[k&h],y[k&h],ee[k&h]); out["plx_"+nm]=a[2]; out["e_"+nm]=b[2]
    return out
if __name__=="__main__":
    print(pd.DataFrame([test(int(s)) for s in sys.argv[1:]]).to_string(float_format="%.4g"))
