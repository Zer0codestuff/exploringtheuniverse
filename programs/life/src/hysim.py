"""Goal 1, step 4 (rules frozen in LOG.md, 2026-12-29): noise spectra and injections through the published recipe. Usage: hysim.py <k> <n> (worker k of n)."""
import sys,os,time,numpy as np; sys.path.insert(0,"programs/life/src"); import safe,hyfwd as F,hyev as E,hydata as Dt
O="data/life/jw/sim/"; os.makedirs(O,exist_ok=True)
R="DMS DMDS C2H6 C2H4 C2H2 C4H2 CH3Cl CH3Br CH3I CH3F CH3CN CH3OH HC3N HCN HCOOH HNO3 HO2 HOCl H2O2 H2CO H2CS COCl2 COF2 CS2 OCS N2O NO2 O3 SO2 SO3 NH3 PH3 SiH4 GeH4 AsH3".split()
G=[f"{g}~{m}{s}" for g in("DMS","DMDS") for m in("","m") for s in range(0,1201,120) if m or s]
CONF=[("K2-18 b","JExoRES"),("K2-18 b","exoTEDRF"),("TOI-732 c","JexoRes"),("GJ 1214 b","Kempton"),("L 168-9 b","Eureka"),("WASP-39 b","Eureka"),("WASP-43 b","Sparta"),("WASP-17 b","ExoTiC"),("HAT-P-12 b","CASCADe")]
N=20000; NS=1000
def noise(r,e,kind,n):
    x=r.normal(size=(n,len(e)))
    if kind=="c":
        for i in range(1,len(e)): x[:,i]=.2*x[:,i-1]+np.sqrt(1-.04)*x[:,i]
    return x*e*(1.35 if kind=="s" else 1)
def bank(pl,extra,a,b,seed=1): g,T,X,Pc,ph=F.draws(pl,N,seed,extra); m,ok,H=F.spectra(pl,g,T,X,Pc,ph,a,b); return m,ok,H,(g,T,X,Pc,ph)
def main(k,n):
    S=Dt.load()
    for c,(pl,red) in enumerate(CONF):
        if c%n!=k: continue
        key=[q for q in S if q[0]==pl and red in q[1]][0]; a,b,y,e=S[key]; r=np.random.default_rng(100+c); fn=O+f"{pl}_{red}".replace(" ","_"); t=time.time(); P=F.P[pl]
        m,ok,H,dr=bank(pl,None,a,b); B=E.prep(m,H,ok,P[0],P[2],e); z,ess,w=E.lnZ(B,y[None],full=True); w=w[0]; M=m.reshape(-1,len(e)); w1=B["w"]; mean=(y*w1).sum()/w1.sum()
        i=r.choice(len(w),3*NS,p=w/w.sum()); base=M[i]-(M[i]@w1/w1.sum())[:,None]+mean; Y=np.concatenate([np.full((NS,len(e)),mean)+noise(r,e,q,NS) for q in "wcs"]+[base[j*NS:(j+1)*NS]+noise(r,e,q,NS) for j,q in enumerate("wcs")])
        if red=="JExoRES":          # second reduction of the same data: common part of the noise 0.85
            e2=S[[q for q in S if q[0]==pl and "JexoPipe" in q[1]][0]][3]; u=(Y-np.r_[np.full((3*NS,len(e)),mean),base])/e; Y2=np.r_[np.full((3*NS,len(e)),mean),base]+(.85*u+np.sqrt(1-.85**2)*r.normal(size=u.shape)*np.repeat(np.tile([1,1,1.35],2),NS)[:,None])*e2; B2=E.prep(m,H,ok,P[0],P[2],e2); z02=E.lnZ(B2,Y2)[0]
        z0,_=E.lnZ(B,Y); gas=[g for g in R+G if g not in P[5]]; L=np.full((len(Y),len(gas)),np.nan,np.float32); L2=L.copy(); es=np.zeros(len(gas)); print(pl,red,"baseline",round(time.time()-t),"s",flush=True); pw={}
        for j,g in enumerate(gas):
            mx,okx,Hx,_=bank(pl,g,a,b); Bx=E.prep(mx,Hx,okx,P[0],P[2],e); z1,s1=E.lnZ(Bx,Y); L[:,j]=z1-z0; es[j]=np.percentile(s1,1)
            if red=="JExoRES": L2[:,j]=E.lnZ(E.prep(mx,Hx,okx,P[0],P[2],e2),Y2)[0]-z02
            if g in("DMS","DMDS","C2H6","CH3Cl"):
                for v in(1e-5,1e-4,1e-3,1e-2):
                    q=r.choice(len(w),200,p=w/w.sum()); gg,T,X,Pc,ph=dr; d,kk=q//Pc.shape[1],q%Pc.shape[1]; mi,_,_=F.spectra(pl,gg+[g],T[d],np.c_[X[d],np.full(200,np.log10(v*F.M_[g]/2.35))],Pc[d,kk][:,None],ph[d,kk][:,None],a,b); mi=mi[:,0]; Yi=mi-(mi@w1/w1.sum())[:,None]+mean+noise(r,e,"w",200); pw[g,v]=E.lnZ(Bx,Yi)[0]-E.lnZ(B,Yi)[0]
            if j%10==0: print(pl,red,j,g,"%.0f s"%(time.time()-t),"draws that count, 1%% level %.0f"%es[j],"DMS so far" if 0 else "",flush=True)
        safe.savez(fn+".npz",gas=gas,L=L,L2=L2,ess=es,pw=np.array([pw[x] for x in pw]),pk=np.array([f"{x[0]}|{x[1]}" for x in pw])); print(fn,"done",round(time.time()-t),flush=True)
    print("DONE",flush=True)
if __name__=="__main__": main(int(sys.argv[1]),int(sys.argv[2]))
