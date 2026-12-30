"""Proposal A (rules frozen in LOG.md): transits of a planet that does not exist, in visits without a transit, read with the published recipe for K2-18 b.
hyfake.py control : K2-18 b itself, both reductions, evidence of DMS, DMDS and any gas
hyfake.py visit <prefix>... : one visit each, output data/life/jw/fake/<prefix>.npz"""
import sys,os,time,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); import safe,hynull as H,hyev as E,hydata as Dt,hyfwd as F
from hysim import R
O="data/life/jw/fake/"; os.makedirs(O,exist_ok=True); BK="data/life/jw/bank/"; REDS={"R1":(2,3),"R2":(2,4)}; ESC={"R1":1/.69,"R2":1/.72}  # factor that brings my formal error of K2-18 b to the published one
S=Dt.load(); a,b,yJ,eJ=S[[q for q in S if q[0]=="K2-18 b" and "JExoRES" in q[1]][0]]; yP,eP=S[[q for q in S if q[0]=="K2-18 b" and "JexoPipe" in q[1]][0]][2:]; MEAN=(yJ/eJ**2).sum()/(1/eJ**2).sum(); RP,RS=F.P["K2-18 b"][0],F.P["K2-18 b"][2]
def lnB(sets,gases=R):
    "sets: list of (Y[spectrum,bin], e). Returns list of ln B[spectrum,gas] and the smallest effective number of draws"
    z={}; out=[np.zeros((len(Y),len(gases))) for Y,_ in sets]; es=[np.zeros((len(Y),len(gases)+1)) for Y,_ in sets]
    for j,g in enumerate(["base"]+list(gases)):
        q=np.load(BK+g+".npz"); m,ok,h=q["m"].astype(float),q["ok"],q["H"].astype(float)
        for i,(Y,e) in enumerate(sets):
            v,s=E.lnZ(E.prep(m,h,ok,RP,RS,e),Y); es[i][:,j]=s
            if j==0: z[i]=v
            else: out[i][:,j-1]=v-z[i]
    return out,es
if __name__=="__main__" and sys.argv[1]=="control":
    t=time.time(); se=[("published JExoRES",yJ,eJ),("published JexoPipe",yP,eP)]
    for r in("R1","R2"):
        for cut in(250,500): q=H.control(*H.own("jw02722002001_04103",REDS[r]),cut,r); se+=[(f"{r} cut {cut} errors x{ESC[r]:.2f}",q[2],q[3]*ESC[r]),(f"{r} cut {cut} published errors",q[2],eJ if r=="R1" else eP)]
    L,es=lnB([(y[None],e) for _,y,e in se]); G=list(R)
    for (n,y,e),l,s in zip(se,L,es): o=np.argsort(-l[0]); print("%-32s DMS %.2f DMDS %.2f | gases with ln B >= 2: %d | best %s | draws %.0f"%(n,l[0,G.index("DMS")],l[0,G.index("DMDS")],(l[0]>=2).sum()," ".join("%s %.1f"%(G[i],l[0,i]) for i in o[:5]),s.min()))
    print(round(time.time()-t),"s")
V=None
def events(p,t,cut0):
    "columns of the known eclipses (box with short sides), from the exoplanet archive for the true time range"
    q=pd.read_parquet("data/life/jw/visits.parquet"); q=q[q.pre==p]; host=q.host.iloc[0] if len(q) else "LHS 3844"; E_=pd.read_parquet("data/life/jw/eph.parquet"); E_=E_[E_.hostname==host]; o=[]; h=(t-cut0)*24; b0,b1=cut0+2400000.5,t[-1]+2400000.5
    for _,e in E_.iterrows():
        ec=0 if not np.isfinite(e.pl_orbeccen) or not np.isfinite(e.pl_orblper) else e.pl_orbeccen*np.cos(np.radians(e.pl_orblper)); D=e.pl_trandur if np.isfinite(e.pl_trandur) else 2
        k=e.pl_ratror if np.isfinite(e.pl_ratror) else .02; im=min(e.pl_imppar if np.isfinite(e.pl_imppar) else .3,.95-k); f=np.sqrt(((1-k)**2-im**2)/((1+k)**2-im**2))  # flat part over full length
        for kind,ph in(("transit",0),("eclipse",.5+2/np.pi*ec)):
            T=e.pl_tranmid+ph*e.pl_orbper; T+=np.ceil((b0-D/48-T)/e.pl_orbper)*e.pl_orbper
            while T<b1+D/48:
                c=(T-b0)*24; g=box(h,c,D,f)
                if g.sum()>5: o.append((e.pl_name.replace(" ","_")+" "+kind,c,D,g,f))
                T+=e.pl_orbper
    return o
def box(h,c,D,f=.94): return np.interp(abs(h-c),[D/2*f,D/2],[1,0])
def refine(ev,T,W,h):
    "rule 2a: centre of an eclipse from the white light if it is seen with more than 10 sigma, at most 1 hour from the ephemeris"
    out=[]; m=max(1,int(1/60/np.median(np.diff(h)))); N=len(h)//m*m; av=lambda v:v[:N].reshape(-1,m).mean(1); hh,TT,WW=av(h),av(T),av(W)     # 1 minute means, for speed
    for n,(name,c,D,g,f) in enumerate(ev):
        rest=[av(q[3]) for i,q in enumerate(ev) if i!=n]; best=None
        for tau in np.geomspace(.004,.2,8):
            for x in c+np.arange(-1,1.001,.025):
                q=box(hh,x,D,f)
                if q.sum()<5 or q.sum()>len(q)-5: continue
                d,s,r,_,_=lsq(design(TT,q,tau,rest),WW[:,None]); k=(r**2).sum()
                if best is None or k<best[0]: best=(k,x,d[0]/s[0])
        out.append((name,best[1],D,box(h,best[1],D,f),best[2]) if best and best[2]>10 else (name,c,D,g,0))
    return out
def design(T,g,tau,ev): x=T-T[0]; return np.c_[np.ones_like(x),x-x.mean(),np.exp(-x/tau),-g,*[-q for q in ev]]
def lsq(A,Y): C=np.linalg.pinv(A.T@A); p=C@(A.T@Y); r=Y-A@p; s=np.sqrt(C[3,3]*(r**2).sum(0)/(len(A)-A.shape[1])); return p[3]/p[0],s/p[0],r,p,np.sqrt(C[3,3])
def visit(p,rep=40):
    from scipy.ndimage import median_filter,uniform_filter1d
    t0=time.time(); rng=np.random.default_rng(int(p[2:13])); o={}; Q={}
    for red,k in REDS.items():
        t,w,F_=H.own(p,k); F_,bad=H.clean(F_); dt=np.median(np.diff(t)); keep=t-t[0]>17.2/1440; W=F_[:,(w>4.8)&(w<10)].sum(1); W=W/np.median(W); ev=events(p,t,t[0])
        if red=="R1":
            n=max(1,int(round(1/1440/dt))); z=uniform_filter1d(W,n); z=z-median_filter(z,max(41,41*n)|1,mode="nearest"); s=1.4826*np.median(abs(z)); fl=np.zeros(len(t),bool)
            for i in np.where(z>5*s)[0]: fl[i:i+int(10/1440/dt)]=True
            o["flare_cut"]=(fl&keep).sum()/keep.sum()
        keep&=~fl
        T=t[keep]; W=W[keep]; ev=refine([q[:3]+(q[3][keep],q[4]) for q in ev],T,W,(T-t[0])*24) if red=="R1" else evR; evR=ev; g0=[q[3] for q in ev]; t1,L_=T[0],T[-1]-T[0]; sc=.48*L_/(2.682/24)
        sh=lambda f: H.shape((T-(t1+f*L_))/sc,0,32.94,79.9,89.55,.0535)
        if red=="R1":
            taus=np.geomspace(.004,.2,24); chi=[(lsq(design(T,sh(.62),q,g0),W[:,None])[2]**2).sum() for q in taus]; tau=taus[int(np.argmin(chi))]; v=[lsq(design(T,sh(f),tau,g0),W[:,None])[4] for f in(.62,.5,.38)]; v0=[lsq(design(T,sh(f),tau,[]),W[:,None])[4] for f in(.62,.5,.38)]; i=int(np.argmin(v)) if v[0]/v0[0]>1.05 else 0; pos=(.62,.5,.38)[i]; o.update(tau_h=tau*24,pos=pos,inflate=v[i]/v0[i],events=[f"{q[0]} {q[1]:.2f} {q[2]:.2f} {q[4]:.0f}" for q in ev],transit=any("transit" in q[0] for q in ev),hours=L_*24)
            A=design(T,sh(pos)*0+1,tau,g0); A=np.delete(A,3,1); r=W-A@(np.linalg.pinv(A)@W); nb=int(5/1440/dt); m5=r[:len(r)//nb*nb].reshape(-1,nb).mean(1); o.update(rms5=m5.std()*1e6,rms5_fore=1.4826*np.median(abs(np.diff(r)))/2**.5/nb**.5*1e6); d=[]                         # blind search for an unlisted transit: boxes of 1 to 2.5 hours
            for D in(1,1.5,2,2.5):
                for c in np.arange(T[0]+D/48,T[-1]-D/48,.1/24):
                    g=(abs(T-c)<D/48).astype(float); gg=g-A@(np.linalg.pinv(A)@g); q=gg@gg
                    if q>.15*g.sum(): d.append((-(gg@r)/q,c,D))
            q=max(d); o.update(dip=q[0]*1e6,dip_at=(q[1]-t[0])*24,dip_len=q[2]); perm=[rng.permutation(len(T)) for _ in range(rep)]
        Y=H.bins(w,F_[keep],a,b); Y/=np.median(Y,0); g=sh(pos); d,s,r,pp,_=lsq(design(T,g,tau,g0),Y); A=design(T,g,tau,g0); q0=pp.copy(); q0[3]=0; base=A@q0; P=np.array([lsq(A,base+r[j])[0] for j in perm]); alt=np.array([lsq(design(T,sh(f),tau,g0),Y)[0] for f in(.62,.5,.38)])
        wd,ws,wr,_,_=lsq(A,W[:,None]); o[red]=dict(d=d*1e6,s=s*1e6,P=P*1e6,alt=alt*1e6,white=(wd[0]*1e6,ws[0]*1e6)); Q[red]=(d*1e6,s*1e6,P*1e6)
    o["n"]=len(T); o["sec"]=time.time()-t0; return o
INJ=[(g,v) for g in("DMS","CH3Cl","NH3") for v in(1e-3,1e-2)]; NA=10
def templates():
    "deviation from the weighted mean (ppm) of the real gas: difference between spectra with and without it, for 10 atmospheres that fit K2-18 b"
    f=BK+"templates.npz"
    if os.path.exists(f): return np.load(f)["T"]
    from hyfault import fit,pick
    z,q,w,M,B,(g0,T,X,Pc,ph)=fit("K2-18 b",None,(a,b,yJ,eJ)); r=np.random.default_rng(77); i=r.choice(len(w),NA,p=w); d,kk=i//Pc.shape[1],i%Pc.shape[1]; o=[]
    for g,v in INJ: o.append(F.spectra("K2-18 b",g0+[g],T[d],np.c_[X[d],np.full(NA,np.log10(v*F.M_[g]/2.35))],Pc[d,kk][:,None],ph[d,kk][:,None],a,b)[0][:,0])
    o=np.array(o); u=1/eJ**2; o-=((o@u)/u.sum())[...,None]; safe.savez(f,T=o); return o
def evidence(p):
    fn=O+p+".npz"
    if os.path.exists(fn): return
    o=visit(p); T=templates().reshape(-1,29); r=np.random.default_rng(int(p[2:13])+1); nz=r.normal(size=(20,29)); sets=[]
    for red,eK in(("R1",eJ),("R2",eP)):
        q=o[red]; e=q["s"]*ESC[red]; u=1/e**2; c=lambda v: v-((v@u)/u.sum())[...,None] if v.ndim>1 else v-(v@u)/u.sum(); d,P,A=c(q["d"]),c(q["P"]),c(q["alt"]); q["S_formal"]=np.sqrt((d**2/q["s"]**2).sum()/28); q["S_perm"]=np.sqrt((P**2/q["s"]**2).sum(1)/28); q["chi_alt"]=np.sqrt((A**2/q["s"]**2).sum(1)/28); q["S_pub"]=q["S_formal"]/ESC[red]
        j=np.arange(len(T)); Y=np.concatenate([d[None],P,A,d+T,P[j%len(P)]+T])+MEAN; sets.append((Y,e)); e2=np.maximum(e,eK); sets.append((d+nz*np.sqrt(np.maximum(e2**2-e**2,0))+MEAN,e2))
    L,es=lnB(sets); out={"gas":R,"L1":L[0],"L2":L[2],"K1":L[1],"K2":L[3],"ess":[x.min() for x in es],"inj":[f"{g} {v:g}" for g,v in INJ]}
    for red in("R1","R2"):
        for k,v in o[red].items(): out[red+"_"+k]=v
    for k,v in o.items():
        if k not in("R1","R2"): out[k]=v
    safe.savez(fn,**out); print(p,"done %.0f + s"%o["sec"],flush=True)
if __name__=="__main__" and sys.argv[1]=="test":
    ev=events; events=lambda *q:[]; o=visit("jw02722002001_04103"); events=ev; print({k:v for k,v in o.items() if k not in("R1","R2")})
    for red in("R1","R2"): q=o[red]; u=1/q["s"]**2; print(red,"white %.0f +- %.0f"%q["white"],"mean %.0f"%((q["d"]@u)/u.sum()),"corr with JExoRES %.2f"%np.corrcoef(q["d"],yJ)[0,1],"formal/published %.2f"%np.median(q["s"]/eJ),"permuted: rms/err %.2f, bias %.1f ppm"%(np.mean([np.std(x/q["s"]) for x in q["P"]]),q["P"].mean()))
    print(templates().std(2).round(0))
if __name__=="__main__" and sys.argv[1]=="visit":
    for p in sys.argv[2:]:
        try: evidence(p)
        except Exception as x: print(p,"Error",repr(x)[:200],flush=True)
