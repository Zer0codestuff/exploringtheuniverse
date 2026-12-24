"""Search 6, sensitivity: objects with the area of the planet but another silhouette cross the same star in the same light curve (at null phases). Which would the frozen test have seen?
Shapes: wedge = isosceles triangle pointing forwards (base = height); half = half disc, straight edge at the back; disc = control. Usage: tsinj.py <worker> <nworkers>"""
import sys,os,json; sys.path.insert(0,"programs/life/src"); from tsym import *
G=np.linspace(-1.9,1.9,96); GX,GY=np.meshgrid(G,G)                                                   # in units of the planet radius, X = direction of motion
def mask(s):
    if s=="disc": m=GX**2+GY**2<1
    if s=="wedge": h=np.sqrt(2*np.pi); m=(GX<h/2)&(GX>-h/2)&(np.abs(GY)<(h/2-GX)/2)                  # area h^2/2 = pi
    if s=="half": r=np.sqrt(2.); m=(GX**2+GY**2<r*r)&(GX>0)                                          # area pi
    return m
def drop(s,k,b,x,c,u=(.4,.25)):
    """relative flux at x = time/T14, exposure c (same units)"""
    m=mask(s); px,py=GX[m]*k,GY[m]*k+b; v=2*np.sqrt(max((1+k)**2-b*b,.05)); fine=np.linspace(-1.3,1.3,261); f=np.zeros(261)
    for i,t in enumerate(fine): r2=(px+v*t)**2+py**2; mu=np.sqrt(np.clip(1-r2,0,1)); f[i]=((r2<1)*(1-u[0]*(1-mu)-u[1]*(1-mu)**2)).mean()
    f*=k*k/(1-u[0]/3-u[1]/6); o=np.arange(7)/6-.5; return 1-np.mean([np.interp(x+c*d,fine,f,left=0,right=0) for d in o],0)
if __name__=="__main__":
    w,nw=int(sys.argv[1]),int(sys.argv[2]); k=table().set_index("kepoi_name"); pl=k[k.koi_disposition!="FALSE POSITIVE"]; R=[]
    for h in("dev","held"):
        for q in(0,1):
            f=f"{D}res_{h}_{q}.jsonl"; R+=[json.loads(l) for l in open(f)] if os.path.exists(f) else []
    R=[r for r in R if "null" in r][w::nw]; out=f"{D}inj_{w}.jsonl"; done=set(json.loads(l)["koi"] for l in open(out)) if os.path.exists(out) else set(); fo=open(out,"a")
    for v in R:
        if v["koi"] in done: continue
        r=k.loc[v["koi"]]; oth=[(q.koi_period,q.koi_time0bk,q.T14) for q in pl[(pl.kepid==r.kepid)].itertuples() if q.Index!=v["koi"]]; s=KOI(np.load(f"{D}lc/{r.kepid}.npz"),r.koi_period,r.koi_time0bk,r.T14,oth); N=np.array(v["null"]); S=np.array(v["S"]); rng=np.random.default_rng(int(r.kepid)+1)
        ph=((s.t-s.t0+s.P/2)%s.P-s.P/2)/s.T; base=s.f/np.interp(np.abs(ph),XN,S); room=s.P/s.T-2*(s.W+.8); lim=(s.W+.8)*s.T if room>1 else 1.0*s.T; H=np.arange(1,int(max(3000,2*s.P/s.cad))); hp=(H*s.cad)%s.P; H=H[(hp>lim)&(hp<s.P-lim)]
        kk=float(np.sqrt(max(v["depth"],1e-6)/1.1)); b=min(float(r.koi_impact) if np.isfinite(r.koi_impact) else .3,.9); res={}
        for sh in("disc","wedge","half"):
            p=[]
            for h in rng.choice(H,5,replace=False)*s.cad:
                x=(s.t-s.t0-h-np.round((s.t-s.t0-h)/s.P)*s.P)/s.T; y=base*drop(sh,kk,b,x,s.cad/s.T); 
                try: q=s.measure(y,h,v["order"]); p.append(float(T2(q["z"],N)[1]) if q is not None else 1.)
                except np.linalg.LinAlgError: p.append(1.)                       # no usable data at this phase: counts as not seen
            res[sh]=p
        fo.write(json.dumps(dict(koi=v["koi"],k=kk,b=b,**res))+"\n"); fo.flush(); print(v["koi"],"depth %.5f"%v["depth"],{a:"%.1e"%np.median(q) for a,q in res.items()},flush=True)
