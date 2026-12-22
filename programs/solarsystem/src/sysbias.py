"""Global solution of ground position offsets on the sky: survey x epoch x (declination knots, RA harmonics), orbit and A2 of every asteroid free.
solve K N: accumulate normal equations of even-numbered asteroids, bins with b%N==K. merge: solve. apply K N: A2 of all asteroids with corrected positions -> data/solarsystem/sb/a??.npz"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,time,os,glob; import jlib as J; from joint import code,OBS
D='data/solarsystem/sb/'; os.makedirs(D,exist_ok=True)
NAMES=['F51','F52','G96','703','V06','704','T05','T08','M22','W68','I41','W84','691','644','699','608','E12','645','other north','other south']; NG=len(NAMES); GI=np.full(50000,-1); 
for i,n in enumerate(NAMES[:18]): GI[code(n)]=i
from joint import Ground
_g=Ground.__new__(Ground); _g.par=np.full((50000,3),np.nan)
for l in open('data/solarsystem/cat/ObsCodes.html'):
    try: _g.par[code(l[:3])]=(np.radians(float(l[4:13])),float(l[13:21]),float(l[21:30]))
    except (ValueError,TypeError,IndexError): pass
GI=np.where(GI>=0,GI,np.where(_g.par[:,2]<0,19,18))
YE=np.array([1995,2003,2010,2015,2020,2027]); NE=5; KN=np.array([-45,-25,-10,5,20,35,55.]); NB=len(KN)+4; NP=NG*NE*2*NB
_o=None
def sky(num,h):
    """RA, Dec (rad, deg) of the observation closest in time at the same station"""
    global _o
    if _o is None: _o=(np.memmap('data/solarsystem/mpcbulk/obs.bin',OBS,mode='r'),np.load('data/solarsystem/mpcbulk/obs.bin.idx.npy'))
    o=np.array(_o[0][_o[1][num]:_o[1][num+1]]); o=o[np.argsort(o['t'],kind='stable')]; j=np.clip(np.searchsorted(o['t'],h[:,0]),1,len(o)-1); j=np.where(np.abs(o['t'][j]-h[:,0])<np.abs(o['t'][j-1]-h[:,0]),j,j-1); return np.radians(o['ra'][j]/3.6e6),o['de'][j]/3.6e6
def basis(ra,de):
    d=np.clip(de,KN[0],KN[-1]); k=np.clip(np.searchsorted(KN,d)-1,0,len(KN)-2); f=(d-KN[k])/(KN[k+1]-KN[k]); B=np.zeros((len(ra),NB)); i=np.arange(len(ra)); B[i,k]=1-f; B[i,k+1]=f; n=len(KN); B[:,n]=np.sin(ra);B[:,n+1]=np.cos(ra);B[:,n+2]=np.sin(2*ra);B[:,n+3]=np.cos(2*ra); return B
def cell(h): y=2010+h[:,0]/365.25; return GI[h[:,1].astype(int)]*NE+np.clip(np.searchsorted(YE,y,side='right')-1,0,NE-1)
def objs(K,N,every=1):
    from final import load
    c,g,_=load(); c=c[c.good].drop_duplicates('num')
    for b in range(20):
        if b%N!=K: continue
        for rep in (0,1):
            q=set(c[(c.bin==b)&(c.rep==rep)].num.values[::every]); 
            if not q: continue
            J.JD='data/solarsystem/rep/' if rep else 'data/solarsystem/joint/'; B=J.Bin(b); num=B.rec[:,1].astype(int)
            for i in np.flatnonzero(np.isin(num,list(q))): yield b,int(num[i]),B.get(i)
def solve(K,N):
    M=np.zeros((NP,NP)); v=np.zeros(NP); n=0; t0=time.time(); cur=None
    for b,num,d in objs(K,N):
        if num%2: continue
        try:
            p=J.fit(d); z,A=p.base(p.Ang[:,1:2]); Q=J.orth(A); h=d['h'][p.m]; ra,de=sky(num,h); B=basis(ra,de)*.01; c=cell(h); uc,ci=np.unique(c,return_inverse=True); m=len(uc); ng=p.ngp; C=np.zeros((len(p.y),2*m*NB)); r=np.arange(ng)[:,None]
            C[p.nG+r,ci[:,None]*NB+np.arange(NB)]=B; C[p.nG+ng+r,(m+ci)[:,None]*NB+np.arange(NB)]=B; C=p.W(C); q0=Q[:len(C)]
            QC=q0.T@C; rz=z-Q@(Q.T@z); G=C.T@C-QC.T@QC; g=C.T@rz[:len(C)]; ix=np.r_[(uc[:,None]*2*NB+np.arange(NB)).ravel(),(uc[:,None]*2*NB+NB+np.arange(NB)).ravel()]; M[np.ix_(ix,ix)]+=G; v[ix]+=g; n+=1
        except Exception as ex: print('fail',num,repr(ex)[:80],flush=True); continue
        if n%5000==0: print(b,n,round(time.time()-t0),flush=True)
        if cur is not None and b!=cur: np.savez(D+f'n{K}.npz',M=M,v=v,n=n)
        cur=b
    np.savez(D+f'n{K}.npz',M=M,v=v,n=n); print('done',n,round(time.time()-t0),flush=True)
def merge():
    M=0;v=0;n=0
    for f in sorted(glob.glob(D+'n?.npz')): z=np.load(f); M=M+z['M'];v=v+z['v'];n+=int(z['n'])
    P=np.eye(NP)/5.**2; x=np.linalg.solve(M+P,v); C=np.linalg.inv(M+P); e=np.sqrt(np.diag(C)); X=x.reshape(NG,NE,2,NB)*10; E=e.reshape(NG,NE,2,NB)*10; np.savez(D+'offsets.npz',X=X,E=E); print('asteroids',n,'chi2 gain %.0f'%(v@x),'for',(E[...,0]<49).sum(),'cells; units mas')   # columns were scaled by 0.01 arcsec, prior 50 mas
    for i in range(NG):
        for j in range(NE):
            if E[i,j,0,2:6].min()<8:
                for k,cn in enumerate(('RA ','Dec')): print('%-11s %d-%d %s'%(NAMES[i],YE[j],YE[j+1],cn),' '.join('%5.0f(%.0f)'%(a,b) for a,b in zip(X[i,j,k],E[i,j,k])))
def corr(num,h,X):
    ra,de=sky(num,h); B=basis(ra,de); c=cell(h); return np.einsum('ij,ikj->ik',B,X.reshape(NG*NE,2,NB)[c])/1000
def apply(K,N,every=1):
    X=np.load(D+'offsets.npz')['X']; R=[]; t0=time.time()
    for b,num,d in objs(K,N,every):
        try:
            o=[b,num]; p=J.fit(d); c,e,_,_=p.solve(p.Ang[:,1:2]); o+=[c[-1],e[-1]]; h=d['h'].copy(); h[:,4:6]-=corr(num,h,X); d['h']=h; p=J.fit(d); c,e,r,_=p.solve(p.Ang[:,1:2]); o+=[c[-1],e[-1]]; c,e,_,_=p.solve(p.Ang[:,2:3]); o+=[c[-1],e[-1],p.f,p.ngdrop/(p.ngdrop+p.ngp)]; R.append(o)
        except Exception as ex: print('fail',num,repr(ex)[:80],flush=True); continue
        if len(R)%5000==0: print(b,len(R),round(time.time()-t0),flush=True); np.savez(D+f'a{K}.npz',x=np.array(R))
    np.savez(D+f'a{K}.npz',x=np.array(R)); print('done',len(R),round(time.time()-t0),flush=True)
if __name__=='__main__':
    a=sys.argv; {'solve':lambda:solve(int(a[2]),int(a[3])),'merge':merge,'apply':lambda:apply(int(a[2]),int(a[3]),int(a[4]) if len(a)>4 else 1)}[a[1]]()
