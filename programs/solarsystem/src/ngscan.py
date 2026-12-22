"""From stored partials: robust joint fits of A1, A2, A3 (one at a time and together) for every object. Output per bin table."""
import numpy as np, sys, glob, os, numba as nb
SC=np.array([1e-7]*3+[1e-9]*3+[1e-13]*3+[1.])
@nb.njit(cache=True)
def lsq(A,r,prior,pc):
    N=A.T@A; b=A.T@r; n=N.shape[0]
    N[n-1,n-1]+=1/prior**2; b[n-1]+=pc/prior**2
    d=np.sqrt(np.diag(N)); M=N/np.outer(d,d); 
    C=np.linalg.inv(M)/np.outer(d,d); q=C@b
    return q,C
@nb.njit(cache=True)
def one(R,sg,P,good,Rk):
    """returns for models 0:none,1:A1,2:A2,3:A3,4:all -> chi2, n ; A and sigma (scaled)"""
    m=good.copy(); n=len(R); out=np.full(18,np.nan)
    base=np.array([0,1,2,3,4,5,9]); full=np.array([0,1,2,3,4,5,6,7,8,9])
    # outlier rejection under the full model so that a real force is not clipped away
    use=full if m.sum()>=16 else base
    for it in range(6):
        if m.sum()<len(use)+2: return out
        A=(P[:,use])/sg.reshape(-1,1); q,C=lsq(A[m],(R/sg)[m],0.4*Rk,0.4*Rk); z=R/sg-A@q
        s=max(1.,1.4826*np.median(np.abs(z[m]))*np.sqrt(m.sum()/(m.sum()-len(use)))); m2=(np.abs(z)<4.5*s)&(sg<1e6)
        if (m2==m).all(): break
        m=m2
    k=m.sum()
    if k<12: return out
    A=P/sg.reshape(-1,1); r=R/sg
    q,C=lsq(A[m][:,base],r[m],0.4*Rk,0.4*Rk); z=r[m]-A[m][:,base]@q; c0=(z*z).sum(); out[0]=c0; out[1]=k; out[2]=q[-1]
    for j in range(3):
        ix=np.array([0,1,2,3,4,5,6+j,9]); q,C=lsq(A[m][:,ix],r[m],0.4*Rk,0.4*Rk); z=r[m]-A[m][:,ix]@q; c=(z*z).sum()+((q[-1]-0.4*Rk)/(0.4*Rk))**2
        out[3+3*j]=q[6]; out[4+3*j]=np.sqrt(C[6,6]); out[5+3*j]=c
    if k>=14:
        q,C=lsq(A[m],r[m],0.4*Rk,0.4*Rk); z=r[m]-A[m]@q; out[12]=(z*z).sum(); out[13]=q[6];out[14]=q[7];out[15]=q[8];out[16]=q[9]; out[17]=np.sqrt(C[8,8])
    return out
def scan(b):
    z=np.load(f'data/solarsystem/fit/b{b:02d}.npz'); rec=z['rec']; ix=z['ix']; P=z['P'].astype(float)*SC; P=np.ascontiguousarray(P)
    st=np.searchsorted(ix,np.arange(len(rec))); en=np.searchsorted(ix,np.arange(len(rec)),'right'); R=z['R'];sg=z['sg'].astype(float);good=z['good']
    O=np.full((len(rec),18),np.nan)
    for i in range(len(rec)):
        a,c=st[i],en[i]
        if c-a<12: continue
        Rk=1329/np.sqrt(.15)*10**(-.2*rec[i,6])/2
        try: O[i]=one(R[a:c],sg[a:c],P[a:c],good[a:c],Rk)
        except Exception: pass
    return rec,O
if __name__=='__main__':
    os.makedirs('data/solarsystem/ng',exist_ok=True)
    for f in sorted(glob.glob('data/solarsystem/fit/b??.npz')):
        b=int(f[-6:-4]); o=f'data/solarsystem/ng/n{b:02d}.npz'
        if os.path.exists(o): continue
        rec,O=scan(b); np.savez(o,rec=rec,O=O); print(b,len(rec),flush=True)
