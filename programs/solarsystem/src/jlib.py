"""Joint linear solutions from data/solarsystem/joint/bXX.npz: error model of the ground data, design matrices, A1/A2/A3 and impulse scans."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import numpy as np, pandas as pd, os, glob, numba as nb, kick, ephem as E
from fm import refmass
JD='data/solarsystem/joint/'
class Bin:
    def __init__(s,b):
        z=np.load(f'{JD}b{b:02d}.npz'); s.b=b
        for k in z.files: setattr(s,k,z[k])
        # objects may be stored in another order than rec: sort everything
        n=len(s.rec); mi=s.mc[:,0].astype(int); nt=np.bincount(s.ix,minlength=n); ng=np.bincount(s.gi,minlength=n)
        if (np.diff(s.ix)<0).any():
            o1=np.repeat(mi,nt[mi]); s.mp=s.mp[np.argsort(o1,kind='stable')]; o2=np.repeat(mi,ng[mi]); s.gm=s.gm[np.argsort(o2,kind='stable')]; s.mc=s.mc[np.argsort(mi,kind='stable')]
            o=np.argsort(s.ix,kind='stable'); 
            for k in ('ix','R','sg','P','geo','nu','g','tid'): setattr(s,k,getattr(s,k)[o])
            o=np.argsort(s.gi,kind='stable'); s.gi=s.gi[o];s.gh=s.gh[o];s.gp=s.gp[o]
        c=lambda i:np.r_[0,np.cumsum(np.bincount(i,minlength=n))]
        s.a=c(s.ix); s.ga=c(s.gi); s.ma=c(s.mc[:,0].astype(int)); nt=np.diff(s.a); ng=np.diff(s.ga); mi=s.mc[:,0].astype(int); s.mo=np.r_[0,np.cumsum(nt[mi])]; s.go=np.r_[0,np.cumsum(ng[mi])]
    def get(s,i):
        """dict of everything for object row i, Gaia sorted by time"""
        a,b=s.a[i],s.a[i+1]; ga,gb=s.ga[i],s.ga[i+1]; ma,mb=s.ma[i],s.ma[i+1]; d=dict(rec=s.rec[i],num=int(s.rec[i,1]),H=s.rec[i,6],R=s.R[a:b],sg=s.sg[a:b].astype(float),P=s.P[a:b].astype(float),geo=s.geo[a:b],nu=s.nu[a:b],g=s.g[a:b],tid=s.tid[a:b],mc=s.mc[ma:mb,1:],h=s.gh[ga:gb],gP=s.gp[ga:gb].astype(float))
        d['M']=np.array([s.mp[s.mo[j]:s.mo[j+1]] for j in range(ma,mb)],float).T.reshape(b-a,mb-ma); d['gM']=np.array([s.gm[s.go[j]:s.go[j+1]] for j in range(ma,mb)],float).reshape(mb-ma,gb-ga,2).transpose(1,2,0) if mb>ma else np.zeros((gb-ga,2,0))
        return d
from joint import code,uncode
# error model of ground stations (arcsec): night-to-night scatter, seasonal bias RA, Dec, constant offset RA, Dec (measured by stcal.py)
ST={'G45':(.16,.13,.075,.03,.12),'703':(.25,.15,.14,-.03,.06),'T05':(.14,.085,.08,-.015,.02),'T08':(.15,.085,.09,.005,.025),'M22':(.15,.085,.09,0,.02),'W68':(.15,.085,.09,0,.02),'F51':(.053,.033,.03,-.012,.013),'F52':(.036,.02,.02,0,.015),
 'G96':(.1,.065,.07,0,.05),'V06':(.1,.065,.07,0,.03),'D29':(.2,.17,.12,-.055,.09),'I41':(.12,.095,.06,-.05,-.01),'J43':(.19,.17,.12,0,.13),'691':(.11,.08,.08,-.18,0),'W84':(.05,.045,.025,.015,.01),'645':(.07,.05,.05,0,0),'568':(.06,.04,.04,0,0),'309':(.06,.04,.04,0,0),
 '704':(.55,.25,.25,0,0),'699':(.45,.25,.25,0,0),'644':(.3,.17,.17,0,0),'608':(.3,.17,.17,0,0),'E12':(.35,.2,.2,0,0),'T09':(.08,.05,.06,-.12,.07),'X05':(.05,.03,.03,0,0),'H15':(.22,.18,.09,0,0),'Z22':(.44,.27,.22,0,-.2)}
STN=np.tile(np.array([.35,.2,.2,0,0]),(50000,1))
for a,b in ST.items(): STN[code(a)]=b
@nb.njit(cache=True)
def whiten(Y,sig,grp,ngr,b):
    n,k=Y.shape
    for i in range(n): Y[i]/=sig[i]
    s=np.zeros(ngr)
    for i in range(n):
        if grp[i]>=0: s[grp[i]]+=(b[i]/sig[i])**2
    U=np.zeros((ngr,k))
    for i in range(n):
        if grp[i]>=0: U[grp[i]]+=b[i]/sig[i]*Y[i]
    for i in range(n):
        g=grp[i]
        if g>=0 and s[g]>0: Y[i]-=(1-1/np.sqrt(1+s[g]))/s[g]*b[i]/sig[i]*U[g]
REF=None
SM=np.load('data/solarsystem/cat/stmod.npy') if os.path.exists('data/solarsystem/cat/stmod.npy') and not os.environ.get('OLDST') else None
class Prob:
    """linear problem of one asteroid. Rows: Gaia transits, then ground RA and Dec normal points, then priors."""
    def __init__(p,d,gsc=1.,gaia=True,ground=True,seas=True,massfac=1.,gkeep=None,trkeep=None):
        global REF
        if REF is None: REF=refmass()
        p.d=d; r=d['rec']; p.tg=r[9]; H=r[6]; Rk=1329/np.sqrt(.15)*10**(-.2*H)/2; k=(d['nu']>0)&(d['sg']<1e3) if gaia else np.zeros(len(d['nu']),bool)
        if trkeep is not None: k&=trkeep
        p.k=k; h=d['h']; m=np.ones(len(h),bool) if ground else np.zeros(len(h),bool)
        if gkeep is not None: m&=gkeep
        p.m=m; h=h[m]; s=STN[h[:,1].astype(int)]; S=np.r_[np.full(3,1e-7),np.full(3,1e-9)]; nm=len(d['mc']); p.nm=nm; p.S=S
        nn=np.maximum(1,h[:,3]); s=SM[h[:,1].astype(int),np.clip((h[:,0]+5480)//1096,0,11).astype(int)].astype(float) if SM is not None else np.c_[s[:,0],s[:,0],s[:,1:]]
        sn=np.sqrt(np.r_[s[:,0]**2/nn,s[:,1]**2/nn]+.01**2)*gsc; ngp=len(h); nG=k.sum(); p.nG=nG; p.ngp=ngp
        p.t=np.r_[d['geo'][k,0],h[:,0],h[:,0]]; p.y=np.r_[d['R'][k],h[:,4]-s[:,4],h[:,5]-s[:,5]]; p.Ps=np.r_[d['P'][k][:,:6],d['gP'][m][:,0,:6],d['gP'][m][:,1,:6]]; p.Ang=np.r_[d['P'][k][:,6:9],d['gP'][m][:,0,6:9],d['gP'][m][:,1,6:9]]*1e-13
        p.A=np.c_[p.Ps*S,np.r_[d['P'][k][:,9],np.zeros(2*ngp)],np.r_[d['M'][k],d['gM'][m][:,0],d['gM'][m][:,1]]]
        # seasons: same station, gap > 100 d
        o=np.lexsort((h[:,0],h[:,1])); g=np.zeros(ngp,int); 
        if ngp: new=np.r_[True,(np.diff(h[o,1])!=0)|(np.diff(h[o,0])>100)]; g[o]=np.cumsum(new)-1
        ns=g.max()+1 if ngp else 0; p.grp=np.r_[np.full(nG,-1),g,g+ns] if seas else np.full(nG+2*ngp,-1); p.ng=2*ns; p.sig=np.r_[d['sg'][k],sn]; p.b=np.r_[np.zeros(nG),s[:,2],s[:,3]]*gsc
        if not seas: p.sig[nG:]=np.sqrt(p.sig[nG:]**2+p.b[nG:]**2)
        ms=np.array([min(1.,REF[int(c[0])][1]/REF[int(c[0])][0]) if int(c[0]) in REF else .5 for c in d['mc']])*massfac; B=np.zeros((1+nm,7+nm)); B[0,6]=1/(.4*Rk)
        for j in range(nm): B[1+j,7+j]=1/max(ms[j],1e-6)
        p.B=B; p.by=np.r_[1.,np.zeros(nm)]; p.ms=ms
    def scale_gaia(p,f): p.sig[:p.nG]=p.d['sg'][p.k]*f
    def W(p,Y): Y=np.array(Y,float); Y=Y[:,None] if Y.ndim==1 else Y; whiten(Y,p.sig,p.grp,max(1,p.ng),p.b); return Y
    def base(p,extra=None):
        A=p.A if extra is None else np.c_[p.A,extra]; n0=A.shape[1]-p.A.shape[1]; a=np.r_[p.W(A),np.c_[p.B,np.zeros((len(p.B),n0))]]; z=np.r_[p.W(p.y)[:,0],p.by]; return z,a
    def solve(p,extra=None):
        z,a=p.base(extra); d=np.sqrt((a**2).sum(0)); d[d==0]=1; q=a/d; N=q.T@q; C=np.linalg.pinv(N,rcond=1e-14,hermitian=True); c=C@(q.T@z); c+=C@(q.T@(z-q@c)); r=z-q@c; return c/d,np.sqrt(np.diag(C))/d,r,C/np.outer(d,d)
    def raw(p,c,extra=None): return (p.y-(p.A if extra is None else np.c_[p.A,extra])@c)
def fit(d,clip=4.5,scale=True,**kw):
    """robust ballistic joint fit; returns Prob with outliers removed, Gaia noise factor and residual statistics"""
    gk=np.ones(len(d['h']),bool); tk=np.ones(len(d['nu']),bool); f=1.
    # robust start: reweighting with a scale that shrinks to 3 sigma, so that wrong identifications cannot steer the first solution
    p=Prob(d,**kw); s0=p.sig.copy(); w=p.y.copy(); nG,ng=p.nG,p.ngp
    for it in range(5):
        zz=np.abs(w)/np.sqrt(s0**2+p.b**2); zG=zz[:nG]; zg=np.maximum(zz[nG:nG+ng],zz[nG+ng:]); 
        cg=3*max(1.,np.median(zg)) if ng else 1.; cG=3*max(1.,1.48*np.median(zG)) if nG else 1.
        p.sig=s0*np.r_[1+(zG/cG)**2,np.tile(1+(zg/cg)**2,2)]**(1. if it>1 else .5); c,*_=p.solve(); w=p.raw(c)
    if ng: gk[np.flatnonzero(p.m)[zg>15*max(1.,np.median(zg)/1.2)]]=False
    if nG>8: tk[np.flatnonzero(p.k)[zG>15*max(1.,1.48*np.median(zG))]]=False
    for it in range(5):
        p=Prob(d,gkeep=gk,trkeep=tk,**kw); p.scale_gaia(f); c,e,r,_=p.solve(); w=p.raw(c); zG=w[:p.nG]/d['sg'][p.k]; f=max(1.,1.4826*np.median(np.abs(zG))) if scale and p.nG>8 else 1.
        s=np.sqrt(p.sig**2+p.b**2); zz=np.abs(w/s)[p.nG:]; bad=(zz[:p.ngp]>clip)|(zz[p.ngp:]>clip); ga_=np.ones(len(gk),bool); W2=None; g2=gk.copy(); g2[np.flatnonzero(p.m)[bad]]=False; t2=tk.copy(); t2[np.flatnonzero(p.k)[np.abs(zG)>6*f]]=False
        if (g2==gk).all() and (t2==tk).all() and it: break
        gk,tk=g2,t2
    p.f=f; p.gk=gk; p.tk=tk; p.ngdrop=(~gk).sum(); p.ntdrop=(~tk).sum(); return p
@nb.njit(cache=True)
def kscan(tks,t,Ps,x,v,tg,sig,grp,ngr,b,Q,r):
    """impulse of 1 um/s in R,T,N at each time: whitened columns, projected on the base Q. Returns dchi2_T, T, sig_T, dchi2_RTN, R,T,N"""
    n=len(t); N=Q.shape[0]; out=np.zeros((len(tks),8))
    for a in range(len(tks)):
        D=kick.kickmat(x,v,tks[a]-tg); C=np.zeros((n,3))
        for i in range(n):
            # reference epoch tg: write the kick as acting on the side of tks away from it does not matter, state offsets are free
            if t[i]>tks[a]:
                for c in range(3):
                    s=0.
                    for j in range(6): s+=Ps[i,j]*D[j,c]
                    C[i,c]=s
        whiten(C,sig,grp,ngr,b); CC=np.zeros((N,3)); CC[:n]=C
        for _ in range(2): CC-=Q@(Q.T@CC)
        G=CC.T@CC; h=CC.T@r; out[a,0]=tks[a]
        if G[0,0]<=0 or G[1,1]<=0 or G[2,2]<=0: continue
        out[a,1]=h[1]**2/G[1,1]; out[a,2]=h[1]/G[1,1]; out[a,3]=1/np.sqrt(G[1,1]); d=np.sqrt(np.diag(G)); M=G/np.outer(d,d)
        for i in range(3): M[i,i]+=1e-9
        q=np.linalg.solve(M,h/d)/d; out[a,4]=(q*h).sum(); out[a,5:8]=q
    return out
SUN=None
def helio(d):
    global SUN
    if SUN is None: SUN=E.Eph(ast=False)
    r=d['rec']; s=SUN.sunearth(np.array([r[9]])); return r[10:13]-s[0][:,0],r[13:16]-s[1][:,0]
def orth(a):
    d=np.sqrt((a**2).sum(0)); d[d==0]=1; q,_=np.linalg.qr(a/d); q,_=np.linalg.qr(q); return q
def scan(p,tks):
    z,a=p.base(); Q=orth(a); r=z-Q@(Q.T@z); r-=Q@(Q.T@r); x,v=helio(p.d); return kscan(np.asarray(tks,float),p.t,p.Ps,x,v,p.tg,p.sig,p.grp,max(1,p.ng),p.b,Q,r)
