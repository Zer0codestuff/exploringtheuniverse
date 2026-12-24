"""Search 6, summary number (added after the frozen test): how much of a one-sided silhouette does each planet have? w = 1 for a wedge (half disc) of the planet's area flying point (round side) first, -1 for the reverse, 0 for a round body.
w = projection of the measured four-shape vector on that of the noise-free shape, with the covariance of the 200 null transits."""
import sys,json; sys.path.insert(0,"programs/life/src"); from tsinj import *
def shape(sh,k,b,c):
    """noise-free four-shape vector of a silhouette: centred where its difference with the time-reversed curve is smallest, same nodes and same projection as in tsym.py"""
    g=np.linspace(-1.6,1.6,1281); f=drop(sh,k,b,g,c); best=None
    for d in np.linspace(-.25,.25,401):
        A=np.interp(XN+d,g,f)-np.interp(-XN+d,g,f); q=(A**2).sum()
        if best is None or q<best[0]: best=(q,d,A)
    d,A=best[1:]; S=(np.interp(XN+d,g,f)+np.interp(-XN+d,g,f))/2; dS=np.gradient(S,NS)[1:]; a=A[1:]-dS*(A[1:]@dS)/(dS@dS); z=[]
    for m_ in MO: h=m_-dS*(m_@dS)/(dS@dS); z.append(a@h/np.sqrt(h@h))
    return np.array(z)
if __name__=="__main__":
    k=table().set_index("kepoi_name"); pl=k[k.koi_disposition!="FALSE POSITIVE"]; o=[]
    for h in("dev","held"):
        for q in(0,1):
            for l in open(f"{D}res_{h}_{q}.jsonl"):
                v=json.loads(l)
                if "null" not in v: continue
                r=k.loc[v["koi"]]; oth=[(q_.koi_period,q_.koi_time0bk,q_.T14) for q_ in pl[(pl.kepid==r.kepid)].itertuples() if q_.Index!=v["koi"]]; s=KOI(np.load(f"{D}lc/{r.kepid}.npz"),r.koi_period,r.koi_time0bk,r.T14,oth); N=np.array(v["null"]); Ci=np.linalg.pinv(np.cov(N.T)); z=np.array(v["z"])-N.mean(0); kk=float(np.sqrt(max(v["depth"],1e-6)/1.1)); b=min(float(r.koi_impact) if np.isfinite(r.koi_impact) else .3,.9); x=((s.t-s.t0+s.P/2)%s.P-s.P/2)/s.T; d=dict(koi=v["koi"],k=kk,b=b,n=v["n"],p=v["p"],set=h)
                for sh in("wedge","half"):
                    a=shape(sh,kk,b,s.cad/s.T)
                    g=a@Ci@a; d["w_"+sh]=float(a@Ci@z/g); d["e_"+sh]=float(g**-.5)
                o.append(d)
                if len(o)%100==0: print(len(o),flush=True)
    d=pd.DataFrame(o); d.to_parquet(D+"shape.parquet"); print(d.describe())
    for sh in("wedge","half"):
        for c in(1/3,1/5,1/10): g=d[(d["e_"+sh]<c)]; print(sh,"error below %.2f"%c,len(g),"planets; |w|>0.5:",(g["w_"+sh].abs()>.5).sum(),g[g["w_"+sh].abs()>.5].koi.tolist()[:30])
