import sys; sys.path.insert(0,'programs/solarsystem/src')
from pass2 import *
import kick
T=Tab(8.);T1=Tab(1.);L=Lib(T); ref=update_gm(T,T1,L)
want=[int(a) for a in sys.argv[1:]]
for f in sorted(glob.glob('data/solarsystem/fit/b??.npz')):
    b=int(f[-6:-4]); rec=np.load(f)['rec']; w=rec[np.isin(rec[:,1],want)]
    if not len(w): continue
    pos={int(r[0]):r for r in w}
    for s,m,q in objects(b,ids=list(pos)):
        o=mk(T.eph,q); r=pos[int(s)]; R,sg,P,geo,nu,cols,hh,ne=second(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T1,L)
        Rk=1329/np.sqrt(.15)*10**(-.2*r[6])/2; g=nu>0; t=geo[g,0]; ms=np.array([ref[c[0]][1]/ref[c[0]][0] for c in cols]); mp=P[g][:,9:-1] if len(cols) else None
        z,A=kick.design(R[g],sg[g],P[g],.4*Rk,.4*Rk,mp,ms if len(cols) else None)
        sv=T.eph.sunearth(np.array([r[9]])); x=r[10:13]-sv[0][:,0]; v=r[13:16]-sv[1][:,0]
        t0=time.time(); c0,out=kick.scan(t,z,A,P[g][:,:6]/sg[g][:,None],x,v,r[9],1.,0,x); dt=time.time()-t0; dof=g.sum()-7
        print(f"{int(r[1])} H={r[6]:.1f} n={g.sum()} chi2/dof={c0/dof:.2f} t={dt:.3f}"); 
        if len(out)==0: continue
        for lab,c in (('T',1),('RTN',2)):
            k=np.argmax(out[:,c]); e=out[k]; nd=dof-(2 if c==1 else 4); s2=max(1,(c0-e[c])/nd); print(f"   {lab}: tk={e[0]:.1f} dchi2={e[c]:.1f} -> rchi2 {(c0-e[c])/nd:.2f} F-sig dchi2/s2={e[c]/s2:.1f} dvT={e[8]:.2f}+-{e[7]*s2**.5:.2f} um/s; RTN={np.round(e[3:6],2)} um/s after={g.sum()-1-e[6]:.0f}")
