"""Density against size, step 3: one linear solution of all masses. dens_solve.py g|m -> data/solarsystem/dens/sol_g.npz (general run) or sol_m.npz (fake twins). Prints no density."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import masses as M, dens_enc as DE, numpy as np, glob, time, scipy.linalg as sl; from fm import refmass; from dens_run import xinj
DD=DE.DD; K=sys.argv[1] if len(sys.argv)>1 else 'g'
def load(f):
    q=np.load(f); z={a:q[a] for a in q.files}; k=np.r_[0,np.flatnonzero(np.diff(z['tg']))+1,len(z['tg'])]; o=0
    for a,b in zip(k[:-1],k[1:]):
        n=b-a; yield (z['tg'][a],z['I'][a:b],z['N'][o:o+n*n].reshape(n,n),z['b'][a:b],z['gm'][a:b],z['enc'][a:b],z['v1'][a:b],z['N1'][o:o+n*n].reshape(n,n),z['null'][a:b]); o+=n*n
def main():
    t0=time.time(); B=DE.bodies(); T=[t for f in sorted(glob.glob(f'{DD}{K}??.npz')) for t in load(f)]; n0=len(T); T=[t for t in T if not M.quadbad(t)]; print(K,'targets',n0,'imprecise kicks dropped',n0-len(T),round(time.time()-t0),'s',flush=True)
    F=M.info(T); keep=[a for a in F if a%DE.TW in B]; rest=sorted((v[0],a) for a,v in F.items() if a%DE.TW not in B and v[0]<2); keep=np.array(sorted(keep+[a for _,a in rest[:3900-len(keep)]])); R=refmass(); pr=np.array([10. if a%DE.TW in B else (min(1.,R[a][1]/R[a][0]) if a in R else .5) for a in keep]); ix={int(a):i for i,a in enumerate(keep)}; n=len(keep); N=np.zeros((n,n)); N1=np.zeros((n,n)); b=np.zeros((n,1+T[0][8].shape[1])); b1=np.zeros(n); b0=np.zeros(n); Nz=np.zeros((n,n)); gm=np.zeros(n); nt=np.zeros(n,int); lost=0
    for t in T:
        l=[(a,ix[int(q)]) for a,q in enumerate(t[1]) if int(q) in ix]
        if not l: continue
        a_=np.array([a for a,_ in l]); k=np.array([c for _,c in l]); g=np.ix_(k,k); h=np.ix_(a_,a_); N[g]+=t[2][h]; b[k,0]+=t[3][a_]; b[k,1:]+=t[8][a_]; gm[k]=t[4][a_]; nt[k]+=1
        if np.isfinite(t[6]).all(): N1[g]+=t[7][h]; b1[k]+=t[6][a_]
        else: lost+=1
    def inv(N): N=N+np.diag(1/pr**2); d=np.sqrt(np.diag(N)); return sl.cho_solve(sl.cho_factor(N/np.outer(d,d)),np.eye(n))/np.outer(d,d)
    C=inv(N); X=C@b; x1=inv(N1)@b1; xi=np.array([xinj(a) if a%DE.TW in B else 0. for a in keep]); np.savez(f'{DD}sol_{K}.npz',keep=keep,x=X[:,0],C=C,null=X[:,1:],x1=x1,xi=xi,gm=gm,nt=nt); e=np.sqrt(np.diag(C)); s=np.array([a%DE.TW in B for a in keep]); print('solved',n,'bodies of the sample',s.sum(),'median error in reference masses',np.median(e[s]).round(3),'targets lost in the injection',lost,round(time.time()-t0),'s')
    nz=X[:,1:]/e[:,None]; print('sign flips: rms of value/error',nz[s].std().round(3)); w=1/e[s]**2; r=x1[s]-X[s,0]; sl_=(w*r*xi[s]).sum()/(w*xi[s]**2).sum(); print('injection: recovered share',sl_.round(4),'+-',(1/np.sqrt((w*xi[s]**2).sum())).round(4))
if __name__=='__main__': main()
