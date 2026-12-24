"""Search 6: is the transit of a planet the same forwards and backwards in time? A(x) = f(+x) - f(-x), x = time from mid transit / duration.
Usage: tsym.py <worker> <nworkers> <dev|held|ctl|all>. One json line per planet in data/life/tsym/res_<worker>.jsonl (resumable)."""
import sys,os,json,numpy as np,pandas as pd
D="data/life/tsym/"; W=2.0; NS=0.05; XN=np.arange(0,.8001,NS); NX=len(XN); NN=200; ORD=(1,2,3)
def modes():
    x=XN[1:]; m=np.array([x*(x<.5), np.where(x>=.5,np.exp(-(x-.5)/.12),0), np.exp(-.5*((x-.45)/.05)**2), ((x>.02)&(x<.4))*1.]); return m/np.sqrt((m**2).sum(1))[:,None]
MO=modes(); MN=("tilt","tail","edge","half")
def basis(x):
    """hat functions in |x| : S (NX columns) and sign(x)*A (NX-1 columns)"""
    a=np.clip(np.abs(x)/NS,0,NX-1-1e-9); i=a.astype(int); u=a-i; return i,u
from numba import njit
@njit(cache=True)
def gmed(a,g,n):
    """median of a in each group; g is sorted because cadences are in time order"""
    o=np.zeros(n); i=0
    for k in range(n):
        j=i
        while j<len(g) and g[j]==k: j+=1
        o[k]=np.median(a[i:j]) if j>i else 0.
        i=j
    return o
class KOI:
    def __init__(s,lc,P,t0,T14,others=()):
        t,f,e,q=lc["t"],lc["f"].astype(float),lc["e"].astype(float),lc["q"]; s.P,s.T=P,T14; bad=lc["c"].copy() if "c" in lc else np.zeros(len(t),bool); cr=bad.copy()
        for p,z,d in others: ph=(t-z+p/2)%p-p/2; bad|=np.abs(ph)<.75*d
        s.t,s.f,s.e,s.bad,s.t0=t,f,e,bad,t0; s.W=min(W,.48*P/T14); s.cad=np.median(np.diff(t[:5000]))
        # The Kepler cosmic ray cleaner lowers the last cadence before a deep ingress (up to 44% of them are flagged against 2%), never the one after egress. Flagged cadences are dropped; if the excess is above 5 points, the zone next to the transit is not used on either side.
        x=((t-t0+P/2)%P-P/2)/T14; h=.5+1.5*s.cad/T14; z=(x<-.5)&(x>-h); o=np.abs(x)>h; s.excess=(cr[z].mean()-cr[o].mean()) if z.any() and o.any() else 0.; s.zone=h if s.excess>.05 else 0.
    def windows(s,shift=0.):
        n=np.round((s.t-s.t0-shift)/s.P).astype(int); x=(s.t-s.t0-shift-n*s.P)/s.T; k=(np.abs(x)<s.W)&~s.bad&((np.abs(x)<=.5)|(np.abs(x)>=s.zone)); g=n[k]; u,g=np.unique(g,return_inverse=True); return np.where(k)[0],g,x[k],len(u),u
    def good(s,g,x,n):
        """transits with points on both sides, before and after, and at least 70% of the cadences"""
        c=np.bincount(g,minlength=n); need=2*s.W*s.T/s.cad; q=[np.bincount(g[(x>a)&(x<b)],minlength=n)>0 for a,b in((-s.W,-.6),(-.5,0),(0,.5),(.6,s.W))]; return (c>=.7*need)&np.all(q,0)
    def detrend(s,y,w,g,x,n,o,mod):
        """divide each transit by a polynomial of order o fitted outside |x|>0.6 to y/mod"""
        k=np.abs(x)>.6; z=x/s.W; V=np.array([z**i for i in range(o+1)]); N=np.zeros((n,o+1,o+1)); R=np.zeros((n,o+1)); r=y/mod
        for i in range(o+1):
            R[:,i]=np.bincount(g[k],(w*r*V[i])[k],minlength=n)
            for j in range(i,o+1): N[:,i,j]=N[:,j,i]=np.bincount(g[k],(w*V[i]*V[j])[k],minlength=n)
        N[:,range(o+1),range(o+1)]+=1e-9*np.trace(N,axis1=1,axis2=2)[:,None]+1e-12; c=np.linalg.solve(N,R[:,:,None])[:,:,0]; return y/np.einsum("ij,ji->i",c[g],V)
    def measure(s,y0,shift,o,S0=None,ttv=True,full=False,sel=None):
        """S and A of the folded transit around t0+shift. y0 = flux of all cadences."""
        i,g,x,n,u=s.windows(shift); ok=s.good(g,x,n); 
        if sel is not None: ok&=sel(u)
        k=ok[g]; i,x=i[k],x[k]; m=np.cumsum(ok)-1; g=m[g[k]]; n=int(ok.sum()); u=u[ok]
        if n<1: return None
        y=y0[i]; w=1/s.e[i]**2; dt=np.zeros(n); S=np.ones(NX) if S0 is None else S0.copy(); keep=np.ones(len(y),bool); A=np.zeros(NX)
        for it in range(5):
            xx=x-dt[g]; j,v=basis(xx); mod=np.where(np.abs(xx)<XN[-1],S[j]*(1-v)+S[np.minimum(j+1,NX-1)]*v,1.); d=s.detrend(y,np.where(keep,w,0),g,xx,n,o,mod); r=d-mod
            AA=np.where(np.abs(xx)<XN[-1],(A[j]*(1-v)+A[np.minimum(j+1,NX-1)]*v)*np.sign(xx)/2,0.); rr=r-AA
            sg=gmed(np.abs(rr),g,n)*1.4826; sg=np.maximum(sg,.5*np.median(s.e[i])); w=1/sg[g]**2; keep=(np.abs(rr)<5*sg[g]) if it>1 else np.ones(len(y),bool)
            dS=np.gradient(S,NS); D_=np.where(np.abs(xx)<XN[-1],(dS[j]*(1-v)+dS[np.minimum(j+1,NX-1)]*v)*np.sign(xx),0.)            # d model / d x
            ww=np.where(keep,w,0); den=np.bincount(g,ww*D_**2,minlength=n); num=-np.bincount(g,ww*(d-mod)*D_,minlength=n); 
            if it>0:
                good=den>50**2 if ttv else np.zeros(n,bool); step=np.where(good,num/np.maximum(den,1e-9),num.sum()/max(den.sum(),1e-9)); dt=dt+np.clip(step,-.1,.1)
            q=np.abs(xx)<XN[-1]; sgn=np.sign(xx[q]); jj,vv,wq=j[q],v[q],ww[q]; M=np.zeros((2*NX,2*NX)); b=np.zeros(2*NX); col=[(jj,1-vv),(jj+1,vv),(jj+NX,(1-vv)*sgn/2),(jj+1+NX,vv*sgn/2)]; yy=d[q]
            for a_,b_ in col:
                b+=np.bincount(a_,wq*b_*yy,minlength=2*NX)
                for c_,d_ in col: M+=np.bincount(a_*2*NX+c_,wq*b_*d_,minlength=4*NX*NX).reshape(2*NX,2*NX)
            dg=np.diag(M)[:NX]; ok_=dg>.02*np.median(dg[dg>0]); M[NX,:]=0; M[:,NX]=0; M[NX,NX]=1; b[NX]=0; M[range(2*NX),range(2*NX)]+=1e-6*np.median(np.diag(M))+1e-12; c=np.linalg.solve(M,b); S,A=np.where(ok_,c[:NX],1.),np.where(ok_,c[NX:],0.)
        use=ok_[1:]; dS=np.gradient(S,NS)[1:]*use; a=A[1:]*use; a=a-dS*(a@dS)/max(dS@dS,1e-30); z=[]
        for m_ in MO: m_=m_*use; h=m_-dS*(m_@dS)/max(dS@dS,1e-30); z.append(a@h/max(np.sqrt(h@h),1e-9))
        r=dict(z=np.array(z),A=A,S=S,n=n)
        if full: r.update(dt=dt,u=u)
        return r
    def run(s,rng,nn=NN):
        r=s.measure(s.f,0,2,full=True); 
        if r is None or r["n"]<3: return None
        S=r["S"]; ph=((s.t-s.t0+s.P/2)%s.P-s.P/2); N_=np.round((s.t-s.t0)/s.P).astype(int); dd=np.zeros(N_.max()-N_.min()+1); dd[r["u"]-N_.min()]=r["dt"]; model=lambda sh:np.interp(np.abs((s.t-s.t0-sh-np.round((s.t-s.t0-sh)/s.P)*s.P)/s.T),XN,S)
        base=s.f/np.interp(np.abs(ph/s.T-dd[N_-N_.min()]),XN,S); room=s.P/s.T-2*(s.W+.8); lim=(s.W+.8)*s.T if room>1 else 1.0*s.T; H=np.arange(1,int(max(3000,2*s.P/s.cad))); hp=(H*s.cad)%s.P; H=H[(hp>lim)&(hp<s.P-lim)]
        if len(H)<60: return None
        sh=rng.choice(H,min(nn,len(H)),replace=False)*s.cad; Z={}
        def null(o,L): 
            q=[s.measure(base*model(h),h,o) for h in L]; return np.array([v["z"] for v in q if v is not None])
        for o in ORD: Z[o]=null(o,sh[:40])
        score={o:np.sum(np.log(1.4826*np.median(np.abs(Z[o]-np.median(Z[o],0)),0)+1e-12)) for o in ORD if len(Z[o])>20}
        if not score: return None
        o=min(score,key=score.get); z=np.concatenate([Z[o],null(o,sh[40:])]); r=s.measure(s.f,0,o,full=True); um=np.median(r["u"]); half=[s.measure(s.f,0,o,sel=q) for q in (lambda u:u%2==0,lambda u:u%2==1,lambda u:u<=um,lambda u:u>um)]
        return dict(order=o,n=int(r["n"]),depth=float(1-S[:4].mean()),z=r["z"].tolist(),null=np.round(z,9).tolist(),A=r["A"].tolist(),S=r["S"].tolist(),half=[None if h is None else h["z"].tolist() for h in half],ttv=float(np.std(r["dt"])),room=float(room),zone=float(s.zone),excess=float(s.excess))
def T2(z,null):
    """Hotelling statistic of one vector against the null vectors, as a Gaussian-equivalent p value (F law)"""
    from scipy.stats import f as F
    m,C=null.mean(0),np.cov(null.T); d=np.asarray(z)-m; n,p=len(null),len(d); t=d@np.linalg.solve(C,d)*n/(n+1); return t,F.sf(t*(n-p)/(p*(n-1)),p,n-p)
def table():
    k=pd.read_parquet(D+"koi.parquet"); k["T14"]=k.koi_duration/24; return k
CTL={12557548:"tail expected",8639908:"tail expected",9941662:"gravity darkening",10748390:"spots",10619192:"spots",11554435:"spots"}
if __name__=="__main__":
    w,nw,what=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; k=table(); pl=k[k.koi_disposition!="FALSE POSITIVE"]; s=pl[(pl.koi_model_snr>30)&(pl.koi_duration>1)]
    if what=="ctl": s=k[k.kepid.isin(CTL)&k.koi_period.notna()]
    if what in("dev","held"): s=s[s.kepid%2==(0 if what=="dev" else 1)]
    s=s.sort_values("koi_model_snr",ascending=False).iloc[w::nw]; out=f"{D}res_{what}_{w}.jsonl"; done=set(json.loads(l)["koi"] for l in open(out)) if os.path.exists(out) else set(); fo=open(out,"a"); 
    for r in s.itertuples():
        f=f"{D}lc/{r.kepid}.npz"
        if r.kepoi_name in done or not os.path.exists(f): continue
        try:
            oth=[(q.koi_period,q.koi_time0bk,q.T14) for q in pl[(pl.kepid==r.kepid)&(pl.kepoi_name!=r.kepoi_name)].itertuples()]; v=KOI(np.load(f),r.koi_period,r.koi_time0bk,r.T14,oth).run(np.random.default_rng(int(r.kepid)))
        except Exception as e: print("failed",r.kepoi_name,repr(e)[:200],flush=True); continue
        if v is None: print("skipped",r.kepoi_name,flush=True); fo.write(json.dumps(dict(koi=r.kepoi_name,kepid=int(r.kepid),skip=1))+"\n"); fo.flush(); continue
        N=np.array(v["null"]); t,p=T2(v["z"],N); s_=N.std(0); v.update(koi=r.kepoi_name,kepid=int(r.kepid),T2=float(t),p=float(p)); fo.write(json.dumps(v)+"\n"); fo.flush(); print(r.kepoi_name,r.kepler_name,"snr %.0f P %.2f n %d order %d depth %.5f T2 %.1f p %.1e"%(r.koi_model_snr,r.koi_period,v["n"],v["order"],v["depth"],t,p),"z/s",np.round((np.array(v["z"])-N.mean(0))/s_,1),"s/depth",np.round(s_/v["depth"],4),flush=True)
