"""Proposal A: the one reading of all fake transits, by the rules frozen in LOG.md (2026-12-29 16:12). Written before any result was seen."""
import os,sys,re,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src")
from scipy.stats import binom,beta,chi2
sh=open("programs/life/src/hyextall.sh").read(); LIST={k:re.search(r'^%s="([^"]*)"'%k,sh,re.M)[1].split() for k in "MSC"}; D="data/life/jw/fake/"
def row(p):
    z=np.load(D+p+".npz"); G=list(z["gas"]); L1,L2=z["L1"],z["L2"]; both=np.minimum(L1,L2); dd=[G.index("DMS"),G.index("DMDS")]; q=np.load("data/life/jw/lc/"+p+".npz"); b=both[0]; o=np.argsort(-b)
    pm=both[1:41]; kb=np.minimum(z["K1"],z["K2"]); inj=both[44:104].reshape(6,10,-1); fo=both[104:164].reshape(6,10,-1); ig=[G.index(x.split()[0]) for x in z["inj"]]
    return dict(pre=p,star=str(q["target"]),ng=int(q["ng"]),hours=float(z["hours"]),pos=float(z["pos"]),dip=float(z["dip"]),dip_len=float(z["dip_len"]),inflate=float(z["inflate"]),flare=float(z["flare_cut"]),rms5=float(z["rms5"]),fore5=float(z["rms5_fore"]),transit=bool(z["transit"]),events="; ".join(z["events"]),white=z["R1_white"][0],e=np.median(z["R1_s"])*1.45,
        S1=float(z["R1_S_formal"]),S2=float(z["R2_S_formal"]),P1=float(z["R1_S_pub"]),P2=float(z["R2_S_pub"]),Sperm=float(np.mean(z["R1_S_perm"])),Salt=float(np.mean(z["R1_chi_alt"])),
        DD=bool((b[dd]>=2).any()),ANY=bool((b>=2).any()),ONE=bool((L1[0]>=2).any()),DD1=bool((L1[0][dd]>=2).any()),best=" ".join("%s %.1f"%(G[i],b[i]) for i in o[:3]),pDD=(pm[:,dd]>=2).any(1).mean(),pANY=(pm>=2).any(1).mean(),pONE=(L1[1:41]>=2).any(1).mean(),kDD=(kb[:,dd]>=2).any(1).mean(),kANY=(kb>=2).any(1).mean(),altANY=(both[41:44]>=2).any(1).mean(),
        **{"inj "+n:(inj[i][:,ig[i]]>=2).mean() for i,n in enumerate(z["inj"])},**{"fore "+n:(fo[i][:,ig[i]]>=2).mean() for i,n in enumerate(z["inj"])},ess=z["ess"].min())
def say(n,t):
    N=len(t); print("\n==",n,N,"visits,",t.star.nunique(),"stars")
    for c in("DD","ANY","ONE"):
        k=int(t[c].sum()); p0=max(t["p"+c].mean(),1/(40*N)); m=next(j for j in range(N+2) if binom.sf(j-1,N,p0)<.005); print("  %-4s passes %d of %d | noise rate %.4f | mark %d | chance of this many or more %.3g | true rate %.2f, 95%% range %.3f to %.3f"%(c,k,N,t["p"+c].mean(),m,binom.sf(k-1,N,p0),k/N,beta.ppf(.025,k,N-k+1) if k else 0,beta.ppf(.975,k+1,N-k) if k<N else 1))
    print("  star votes: ANY %.2f of %d, DD %.2f"%(t.groupby("star").ANY.mean().sum(),t.star.nunique(),t.groupby("star").DD.mean().sum()),"| three places: ANY %.3f"%t.altANY.mean(),"| at the errors of K2-18 b: ANY %.3f DD %.4f"%(t.kANY.mean(),t.kDD.mean()))
    r=np.random.default_rng(1); st=t.star.unique()
    for c in("S1","S2","P1","P2"):
        B=[pd.concat([t[t.star==s] for s in r.choice(st,len(st))])[c].mean() for _ in range(1000)]; print("  S %s mean %.3f median %.3f range %.2f to %.2f, bootstrap over stars %.2f to %.2f"%({"S":"formal errors","P":"published size"}[c[0]]+" R"+c[1],t[c].mean(),t[c].median(),t[c].min(),t[c].max(),*np.percentile(B,[2.5,97.5])),"| permuted %.3f"%t.Sperm.mean() if c=="S1" else "")
    print("  gas found:"," ; ".join("%s %.2f (forecast %.2f)"%(c[4:],t[c].mean(),t["fore"+c[3:]].mean()) for c in t if c.startswith("inj")))
if __name__=="__main__":
    miss=[p for k in "MS" for p in LIST[k] if not os.path.exists(D+p+".npz")]
    if miss and "part" not in sys.argv: sys.exit("not complete, nothing shown: %d missing"%len(miss))
    T=pd.DataFrame([dict(row(p),set=k) for k in "MSC" for p in LIST[k] if os.path.exists(D+p+".npz")]); T["out"]=np.where((T.dip>300)&(T.dip_len>1),"dip",np.where(T.transit,"transit",np.where((T.rms5>200)&(T.rms5>3*T.fore5),"broken",np.where(T.inflate>1.5,"eclipse in the way","")))); T.loc[T.set=="C","out"]="control"; T.to_csv("data/life/jw/fake_summary.csv",index=False)
    pd.set_option("display.width",260,"display.max_columns",40,"display.max_rows",60); print(T[["pre","set","star","ng","hours","pos","dip","dip_len","inflate","flare","rms5","white","e","S1","S2","P1","P2","DD","ANY","ONE","pANY","best","out"]].to_string(index=False,float_format="%.2f"))
    K=T[T.out==""]; say("MAIN",K[K.set=="M"]); say("MAIN without LHS 3844",K[(K.set=="M")&~K.star.str.contains("3844")]); say("SECOND",K[K.set=="S"]); say("ALL",K); say("ALL, exclusions ignored",T[T.set!="C"])
    for x in("S1","P1"): r=K[["e",x]].corr("spearman").iloc[0,1]; print(x,"against error size, rank correlation %.2f"%r,"| against groups %.2f"%K[["ng",x]].corr("spearman").iloc[0,1])
    for lo,hi in((0,1.2),(1.2,1.6),(1.6,99)): q=K[(K.S1>=lo)&(K.S1<hi)]; print("S formal %.1f to %.1f: %d visits, ANY %d"%(lo,hi,len(q),q.ANY.sum()))
