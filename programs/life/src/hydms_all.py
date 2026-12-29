"""Goal 1: (1) DMS on K2-18 b with ALL points of the table; (2) DMS chosen beforehand under white noise, 40,000 spectra, both reductions (check against A. Canli, Zenodo 25582764: 0.0004 to 0.0005)"""
import sys,time,numpy as np; sys.path.insert(0,"programs/life/src"); import hyfwd as F,hyev as E,hydata as Dt,hyctl as C
S={k:v for k,v in Dt.load().items() if k[0]=="K2-18 b" and k[1].split()[-1]=="Madhusudhan"}
for k in(80,400,100000) if "points" in sys.argv else ():
    t=time.time(); b=C.one("K2-18 b",None,S,20000,1,k)
    for g in("DMS","DMDS"): x=C.one("K2-18 b",g,S,20000,1,k); print("points per bin",k,g," ".join("%s %.3f"%(q[1].split()[2],x[q][0]-b[q][0]) for q in S),"%.0f s"%(time.time()-t),flush=True)
(a,b,y,e),(_,_,y2,e2)=[S[[q for q in S if x in q[1]][0]] for x in("JExoRES","JexoPipe")]; r=np.random.default_rng(9); n=40000; pl="K2-18 b"
def bank(g): m,ok,H=F.spectra(pl,*F.draws(pl,20000,1,g),a,b); return m,[E.prep(m,H,ok,F.P[pl][0],F.P[pl][2],s) for s in(e,e2)]
m,B0=bank(None); w=E.lnZ(B0[0],y[None],full=True)[2][0]; i=r.choice(len(w),n,p=w/w.sum()); M=m.reshape(-1,len(e))[i]; u=1/e**2; M=M-(M@u/u.sum())[:,None]+(y@u)/u.sum(); u1=r.normal(size=M.shape); u2=.85*u1+np.sqrt(1-.85**2)*r.normal(size=M.shape); Y=[M+u1*e,M+u2*e2]
m,B1=bank("DMS"); L=np.array([E.lnZ(B1[j],Y[j])[0]-E.lnZ(B0[j],Y[j])[0] for j in(0,1)]); lo=L.min(0); np.save("data/life/jw/sim/dms_alone.npy",L)
for v in(2.0,2.08): print("DMS alone, both reductions, ln B >=",v,":",(lo>=v).sum(),"of",n,"=",(lo>=v).mean(),"; one reduction",(L[0]>=v).mean(),flush=True)
