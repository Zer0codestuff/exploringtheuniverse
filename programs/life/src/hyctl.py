"""Goal 1, control: evidence of the baseline and of single gases against the values of Binet et al. 2026."""
import sys,time,numpy as np; sys.path.insert(0,"programs/life/src"); import hyfwd as F,hyev as E,hydata as Dt
def chi2(B,y): e,w=B['e'],B['w']; d=(y-(y*w).sum()/w.sum())/e; return ((d-B['D'][B['ok']])**2).sum(1).min()
def one(pl,extra,sets,n=20000,seed=1,k=80):
    g,T,X,Pc,ph=F.draws(pl,n,seed,extra); grids={}; o={}
    for key,(a,b,y,e) in sets.items(): grids.setdefault((tuple(np.round(a,2)),tuple(np.round(b,2))),[]).append((key,y,e))
    for (a,b),L in grids.items():
        m,ok,H=F.spectra(pl,g,T,X,Pc,ph,np.array(a),np.array(b),k)
        for key,y,e in L: B=E.prep(m,H,ok,F.P[pl][0],F.P[pl][2],e); z,s=E.lnZ(B,y[None]); o[key]=(z[0],s[0],chi2(B,y))
    return o
if __name__=="__main__":
    S=Dt.load(); pl=sys.argv[1]; s={k:v for k,v in S.items() if k[0]==pl}; n=int(sys.argv[3]) if len(sys.argv)>3 else 20000; t=time.time(); b=one(pl,None,s,n); print(pl,"baseline, seconds",round(time.time()-t,1))
    for k,(z,q,c2) in b.items(): y,e=s[k][2:]; print("  %-30s ln Z %.2f (unit of depth 1: %.2f) best chi2 %.1f, draws that count %.0f, flat %.2f"%(k[1],z,z+len(y)*np.log(1e6),c2,q,E.flat(y[None],e)[0]))
    for g in sys.argv[2].split(","):
        if g: t=time.time(); r=one(pl,g,s,n); print("  +%-6s"%g," ".join("%+.2f(%.0f, %.1f)"%(r[k][0]-b[k][0],r[k][1],r[k][2]) for k in s),"  %.0f s"%(time.time()-t),flush=True)
