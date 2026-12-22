import sys; sys.path.insert(0,'programs/solarsystem/src')
from pass2 import *
T=Tab(8.);T1=Tab(1.);L=Lib(T); update_gm(T,T1,L)
from ngscan import one,SC
want=[int(a) for a in sys.argv[1:]]
for f in sorted(glob.glob('data/solarsystem/fit/b??.npz')):
    b=int(f[-6:-4]); rec=np.load(f)['rec']; w=rec[np.isin(rec[:,1],want)]
    if not len(w): continue
    pos={int(r[0]):r for r in w}
    for s,m,q in objects(b,ids=list(pos)):
        o=mk(T.eph,q); r=pos[int(s)]; t0=time.time(); R,sg,P,geo,nu,cols,hh,ne=second(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T1,L)
        Rk=1329/np.sqrt(.15)*10**(-.2*r[6])/2; g=nu>0
        O=one(R,sg,np.ascontiguousarray(np.c_[P[:,:9],P[:,-1]]*SC),g,Rk); k=O[1]
        print(f"{int(r[1])} H={r[6]:.1f} nt={o.nt} used={k:.0f} rchi2 pass1={r[7]:.2f} now={O[0]/(k-7):.2f}",' '.join(f"A{j+1}={O[3+3*j]*1e-13:.2e} z={O[3+3*j]/O[4+3*j]/max(1,np.sqrt(O[5+3*j]/(k-8))):.1f} ({O[5+3*j]/(k-8):.2f});" for j in range(3)),f'h={hh} nextra={ne} t={time.time()-t0:.2f}')
        # masses
        A0=np.c_[P[:,:6],P[:,-1]]*np.r_[SC[:6],1]
        for a,c in enumerate(cols):
            A=np.c_[A0,P[:,9+a]]/sg[:,None]; A=A[g]; N=A.T@A; N[6,6]+=1/(.4*Rk)**2; bb=A.T@(R/sg)[g]; bb[6]+=1/(.4*Rk); C=np.linalg.inv(N); qq=C@bb; print(f"    perturber {c[0]} gm0={c[1]/E.GMS:.2e} Msun dv={c[2]:.2e} m/s b={c[3]:.4f} t={c[4]:.0f} dM/M={qq[-1]:.2f}+-{np.sqrt(C[-1,-1]):.2f} rchi2={((R/sg)[g]-A@qq).__pow__(2).sum()/(g.sum()-8):.2f}")
