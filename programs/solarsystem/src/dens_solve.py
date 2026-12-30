"""Density against size, step 3: one linear solution of all masses. dens_solve.py g|m -> data/solarsystem/dens/sol_g.npz (general run, first pass), sol_h.npz (second pass) or sol_m.npz (fake twins). Prints no density."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import masses as M, dens_enc as DE, numpy as np, glob, time, scipy.linalg as sl; from fm import refmass; from dens_run import xinj
DD=DE.DD; K=sys.argv[1] if len(sys.argv)>1 else 'g'; OFF=int(sys.argv[2]) if len(sys.argv)>2 else 1; GB=[0,17,18.5,19.5,23]
def load(f):
    q=np.load(f); z={a:q[a] for a in q.files}; k=np.r_[0,np.flatnonzero(np.diff(z['tg']))+1,len(z['tg'])]; o=0
    ex=(lambda j,a,b:(z['voff'][a:b],z['koff'][j],z['onull'][j])) if 'voff' in z else (lambda j,a,b:None)
    for j,(a,b) in enumerate(zip(k[:-1],k[1:])):
        n=b-a; yield (z['tg'][a],z['I'][a:b],z['N'][o:o+n*n].reshape(n,n),z['b'][a:b],z['gm'][a:b],z['enc'][a:b],z['v1'][a:b],z['N1'][o:o+n*n].reshape(n,n),z['null'][a:b],ex(j,a,b)); o+=n*n
def main():
    t0=time.time(); B=DE.bodies(); T=[t for f in sorted(glob.glob(f'{DD}{K}??.npz')) for t in load(f)]; n0=len(T); T=[t for t in T if not M.quadbad(t)]; print(K,'targets',n0,'imprecise kicks dropped',n0-len(T),round(time.time()-t0),'s',flush=True)
    F=M.info(T); keep=[a for a in F if a%DE.TW in B]; rest=sorted((v[0],a) for a,v in F.items() if a%DE.TW not in B and v[0]<2); keep=np.array(sorted(keep+[a for _,a in rest[:3900-len(keep)]])); R=refmass(); pr=np.array([10. if a%DE.TW in B else (min(1.,R[a][1]/R[a][0]) if a in R else .5) for a in keep]); ix={int(a):i for i,a in enumerate(keep)}; nb=len(keep); NO=len(GB)-1; pr=np.r_[pr,np.full(NO,1e2)]; n=nb+NO; N=np.zeros((n,n)); N1=np.zeros((n,n)); b=np.zeros((n,1+T[0][8].shape[1])); b1=np.zeros(n); b0=np.zeros(n); Nz=np.zeros((n,n)); gm=np.zeros(n); nt=np.zeros(n,int); lost=0
    for t in T:
        l=[(a,ix[int(q)]) for a,q in enumerate(t[1]) if int(q) in ix]
        if not l: continue
        a_=np.array([a for a,_ in l]); k=np.array([c for _,c in l]); g=np.ix_(k,k); h=np.ix_(a_,a_); N[g]+=t[2][h]; b[k,0]+=t[3][a_]; b[k,1:]+=t[8][a_]; gm[k]=t[4][a_]; nt[k]+=1
        if np.isfinite(t[6]).all(): N1[g]+=t[7][h]; b1[k]+=t[6][a_]
        else: lost+=1
        if t[9] is not None:                       # published motion offset of DR4 (dens_run.offset): one free scale per range of brightness
            v,(_,G,k0,k1,kk,_),kn=t[9]; j=nb+min(NO-1,max(0,np.searchsorted(GB,G)-1)); N[j,j]+=kk; N1[j,j]+=kk; N[k,j]+=v[a_]; N[j,k]+=v[a_]; N1[k,j]+=v[a_]; N1[j,k]+=v[a_]; b[j,0]+=k0; b[j,1:]+=kn; b1[j]+=k1
    if OFF==0: N[nb:,:nb]=N[:nb,nb:]=N1[nb:,:nb]=N1[:nb,nb:]=0       # variant: offset ignored
    def inv(N): N=N+np.diag(1/pr**2); d=np.sqrt(np.diag(N)); return sl.cho_solve(sl.cho_factor(N/np.outer(d,d)),np.eye(n))/np.outer(d,d)
    C=inv(N); X=C@b; x1=inv(N1)@b1; print('motion offset, share of the published size by G range',GB,X[nb:,0].round(3),'+-',np.sqrt(np.diag(C))[nb:].round(3)) if NO else None; X=X[:nb]; C=C[:nb,:nb]; x1=x1[:nb]; pr=pr[:nb]; gm=gm[:nb]; nt=nt[:nb]; n=nb; xi=np.array([xinj(a) if a%DE.TW in B else 0. for a in keep]); np.savez(f"{DD}sol_{K}{'' if OFF else '_nooff'}.npz",keep=keep,x=X[:,0],C=C,null=X[:,1:],x1=x1,xi=xi,gm=gm,nt=nt,pr=pr); e=np.sqrt(np.diag(C)); s=np.array([a%DE.TW in B for a in keep]); print('solved',n,'bodies of the sample',s.sum(),'median error in reference masses',np.median(e[s]).round(3),'targets lost in the injection',lost,round(time.time()-t0),'s')
    nz=X[:,1:]/e[:,None]; print('sign flips: rms of value/error',nz[s].std().round(3)); w=1/e[s]**2; r=x1[s]-X[s,0]; sl_=(w*r*xi[s]).sum()/(w*xi[s]**2).sum(); print('injection: recovered share',sl_.round(4),'+-',(1/np.sqrt((w*xi[s]**2).sum())).round(4)); ex=xi-C@(xi/pr**2)      # what the priors alone let through
    z=x1-X[:,0]; share=lambda q,k:((w_:=1/e[k]**2)*q[k]*ex[k]).sum()/(w_*ex[k]**2).sum(); wx=lambda q,k:((1/e[k]**2)*q[k]*xi[k]).sum()/((1/e[k]**2)*xi[k]**2).sum(); print('expected share with these priors %.4f; found/expected %.4f; rms of (found-expected)/error %.4f'%(wx(ex,s),share(z,s),np.sqrt((((z-ex)[s]/e[s])**2).mean())))
    q=np.argsort(-e[s]); I=np.flatnonzero(s)[q]; [print('  error %.2f to %.2f reference masses: expected %.4f found %.4f ratio %.4f'%(e[k].min(),e[k].max(),wx(ex,k),wx(z,k),share(z,k))) for k in np.array_split(I,6)]
if __name__=='__main__': main()
