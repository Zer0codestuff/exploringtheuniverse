"""Goal 1, fault test (rules in LOG.md, 2026-12-29): the pattern of a temperate planet put into other planets as if it were an instrument fault. How often does a molecule "appear"?
Also power for real gases. Usage: hyfault.py <k> <n>. Output data/life/jw/fault/<planet>_<reduction>.npz: L[case,spectrum,gas] = ln B"""
import sys,os,time,glob,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); import safe,hyfwd as F,hyev as E,hydata as Dt; from hysim import R,noise
O="data/life/jw/fault/"; os.makedirs(O,exist_ok=True); NS=250; N=20000
CONF=[("L 168-9 b","Eureka"),("GJ 1214 b","Kempton"),("GJ 367 b","Canli"),("WASP-39 b","Eureka"),("WASP-43 b","Sparta"),("WASP-17 b","ExoTiC"),("HAT-P-12 b","CASCADe"),("K2-18 b","JExoRES"),("TOI-732 c","JexoRes")]
KMAG={"K2-18 b":8.90,"TOI-732 c":8.20,"TOI-270 d":8.25,"GJ 1214 b":8.78,"L 168-9 b":7.08,"GJ 367 b":5.78,"WASP-39 b":10.20,"WASP-43 b":9.27,"WASP-17 b":10.22,"HAT-P-12 b":10.11}   # 2MASS
def data():
    S=Dt.load(); t=pd.read_csv(glob.glob("data/life/jw/canli/x/*/tables/spectra.csv")[0]); t=t[t.used==1]          # digitised by A. Canli, Zenodo 25582764
    for a,p,r in(("TOI-270d","TOI-270 d","JExoRES"),("GJ367b","GJ 367 b","one")): q=t[(t.planet==a)&(t.reduction==r)]; S[p,r+" Canli"]=(q.wavelength_um.values-q.half_width_um.values,q.wavelength_um.values+q.half_width_um.values,q.depth_ppm.values,q.error_ppm.values)
    return S
pick=lambda S,pl,red: S[[q for q in S if q[0]==pl and red in q[1]][0]]
def fit(pl,extra,s):
    a,b,y,e=s; dr=F.draws(pl,N,1,extra); m,ok,H=F.spectra(pl,*dr,a,b); B=E.prep(m,H,ok,F.P[pl][0],F.P[pl][2],e); z,_,w=E.lnZ(B,y[None],full=True); w=w[0]/w[0].sum(); u=1/e**2; M=m.reshape(-1,len(e)); M=M-(M@u/u.sum())[:,None]; return z[0],w@M,w,M,B,dr
def patterns(S):
    f=O+"patterns.npz"
    if os.path.exists(f): return dict(np.load(f))
    o={}
    for tag,pl,red in(("K2","K2-18 b","JExoRES"),("T732","TOI-732 c","JexoRes"),("T270","TOI-270 d","JExoRES")):
        a,b,y,e=pick(S,pl,red); u=1/e**2; mean=(y@u)/u.sum(); q=fit(pl,None,(a,b,y,e))[1]; o[tag+"_w"]=(a+b)/2; o[tag]=y-mean-q; o[tag+"_e"]=e; o[tag+"_depth"]=mean
        if tag=="K2": o["K2s"]=fit(pl,"DMS",(a,b,y,e))[1]-q; o["K2s_w"]=o["K2_w"]
    safe.savez(f,**o); return o
def put(w,p,a,b): return np.mean([np.interp(a+(b-a)*i,w,p,left=0,right=0) for i in np.linspace(0,1,9)],0)
def cases(o,pl,a,b,e,mean):
    w=o["K2_w"]; f=put(w,o["K2"],a,b); C={"none":0*f}; se=put(w,o["K2"]/o["K2_e"],a,b)*e; kc=10**(.4*(KMAG[pl]-KMAG["K2-18 b"])); kd=mean/o["K2_depth"]
    for x in(.5,1,2): C[f"ppm x{x}"]=x*f; C[f"noise x{x}"]=x*se; C[f"counts x{x}"]=x*f*kc; C[f"depth x{x}"]=x*f*kd
    C["smooth x1"]=put(w,o["K2s"],a,b); C["shift +3"]=put(w,np.roll(o["K2"],3),a,b); C["shift -3"]=put(w,np.roll(o["K2"],-3),a,b)
    for t in("T732","T270"): C[t+" x1"]=put(o[t+"_w"],o[t],a,b)
    return C
INJ=[(g,v) for g in("NH3","DMS","DMDS","C2H6","CH3Cl") for v in(1e-4,1e-3,1e-2)]
def main(k,n):
    S=data(); o=patterns(S)
    for c,(pl,red) in enumerate(CONF):
        fn=O+f"{pl}_{red}.npz".replace(" ","_")
        if c%n!=k or os.path.exists(fn): continue
        a,b,y,e=pick(S,pl,red); r=np.random.default_rng(500+c); t=time.time(); z,q,w,M,B,(g0,T,X,Pc,ph)=fit(pl,None,(a,b,y,e)); u=1/e**2; mean=(y@u)/u.sum(); i=r.choice(len(w),NS,p=w); nz=noise(r,e,"w",NS); C=cases(o,pl,a,b,e,mean)
        Y=[M[i]+mean+nz+C[x] for x in C]; names=list(C); d,kk=i//Pc.shape[1],i%Pc.shape[1]              # same true spectra and same noise in all cases
        for g,v in INJ:
            if g in g0: continue
            m=F.spectra(pl,g0+[g],T[d],np.c_[X[d],np.full(NS,np.log10(v*F.M_[g]/2.35))],Pc[d,kk][:,None],ph[d,kk][:,None],a,b)[0][:,0]; Y.append(m-(m@u/u.sum())[:,None]+mean+nz); names.append(f"gas {g} {v:g}")
        Y=np.concatenate(Y); z0,ess=E.lnZ(B,Y); gas=[g for g in R if g not in g0]; L=np.full((len(Y),len(gas)),np.nan,np.float32)
        for j,g in enumerate(gas):
            m,ok,H=F.spectra(pl,*F.draws(pl,N,1,g),a,b); L[:,j]=E.lnZ(E.prep(m,H,ok,F.P[pl][0],F.P[pl][2],e),Y)[0]-z0
        L=L.reshape(len(names),NS,-1); safe.savez(fn,L=L,gas=gas,case=names,ess=ess.reshape(len(names),NS),rms=[C[x].std() for x in C],err=np.median(e)); print(pl,red,"%.0f s"%(time.time()-t),flush=True)
        for j,x in enumerate(names): s=(x.split()+[""])[1]; print("   %-16s any %.2f  own %.2f  n %.1f  ess 5%% %.0f"%(x,(L[j]>=2).any(1).mean(),(L[j][:,gas.index(s if s in gas else "DMS")]>=2).mean(),(L[j]>=2).sum(1).mean(),np.percentile(ess.reshape(len(names),NS)[j],5)),flush=True)
    print("DONE",flush=True)
if __name__=="__main__": main(int(sys.argv[1]),int(sys.argv[2]))
