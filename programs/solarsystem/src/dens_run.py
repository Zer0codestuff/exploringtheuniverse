"""Density against size, step 2. Per target the reduced normal equations of its perturber masses, 200 sign flips of whole visits and one injection of random extra masses.
dens_run.py gen k nw: from the files of the general run (joint/, rep/), which already hold every useful pair of a target and a real body -> data/solarsystem/dens/gXX.npz
dens_run.py twin k nw: joint fits of the 40 best targets of every fake twin (dens_enc.py) with a mass column for it -> data/solarsystem/dens/mXX.npz; the large joint file is removed afterwards.
gen2 k nw: second pass of gen: the masses solved by dens_solve.py g are subtracted BEFORE outliers are cut and noise is scaled (the first pass cuts part of strong mass signals), then added back in the equations -> hXX.npz
test: dens_run.py test BIN N"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import joint as Jn, jlib as J, glob
from joint import *
import dens_enc as DE
from fm import refmass
DD=DE.DD; NTOP=40; NF=200
def xinj(i): return np.random.default_rng([20261229,int(i)]).uniform(0,1)     # injected extra mass, unit: reference mass
def targets():
    e=np.concatenate([np.load(f'{DD}e{b:02d}.npy') for b in range(20)]) if all(os.path.exists(f'{DD}e{b:02d}.npy') for b in range(20)) else np.concatenate([np.load(f) for f in sorted(glob.glob(DD+'e??.npy'))]); e=DE.top(e[e[:,1]>=DE.TW],NTOP); W={}
    for t,b in e[:,:2].astype(int): W.setdefault(int(t),[]).append(int(b))
    return W
KT=None
def offset(d):
    """published along-scan offset of moving sources in DR4 (Bayraktar, Zenodo 25572628): k(G) times the apparent motion along the scan, in mas per transit"""
    global KT
    if KT is None:
        import unk_link as L; from scipy.interpolate import CubicSpline; g=np.arange(1600.,3750.,2.); P=np.array([L.Q.planets(t)[[0,3]] for t in g]); q=np.loadtxt(DD+'k_by_magnitude.csv',delimiter=',',skiprows=1); KT=CubicSpline(g,P[:,1]).derivative(),CubicSpline(g,P[:,0]).derivative(),q
    ve,vs,q=KT; t=d['geo'][:,0]; Y=d['rec'][10:16]; mu=.01720209895**2; x,v=Y[:3].astype(float),Y[3:].astype(float); x,v=J.helio(d); r0=np.linalg.norm(x); a=1/(2/r0-v@v/mu); n=np.sqrt(mu/a**3); ec,es=1-r0/a,x@v/np.sqrt(mu*a); dt=t-d['rec'][9]; E=n*dt
    for _ in range(12): E=E-(E-ec*np.sin(E)+es*(1-np.cos(E))-n*dt)/(1-ec*np.cos(E)+es*np.sin(E))
    rr=a*(1-ec*np.cos(E)+es*np.sin(E)); fd=-np.sqrt(mu*a)/(rr*r0)*np.sin(E); gd=1-a/rr*(1-np.cos(E)); V=fd[:,None]*x+gd[:,None]*v
    ra,de,pa,D=(d['geo'][:,i] for i in (5,6,4,2)); ca,sa,cd,sd,sp,cp=np.cos(ra),np.sin(ra),np.cos(de),np.sin(de),np.sin(pa),np.cos(pa); al=np.c_[-sa*sp-sd*ca*cp,ca*sp-sd*sa*cp,cd*cp]
    w=((V-1.01*(ve(t)-vs(t)))*al).sum(1)/D*206264806.247/86400                 # mas per second; positions heliocentric, Gaia at L2
    return w*q[np.clip(np.searchsorted(q[:,1],np.nan_to_num(d['g'],nan=20.)),0,len(q)-1),2]*1e-3
def red(d,isb,rng=None,off=None):
    p=J.fit(d)
    if p.f>20 or not p.nm: return None
    z,a=p.base(); sc=np.sqrt((a**2).sum(0)); a=a[:-p.nm]; z=z[:-p.nm]; Q=J.orth(a[:,:7]); X=a[:,7:]-Q@(Q.T@a[:,7:]); X-=Q@(Q.T@X); r=z-Q@(Q.T@z); r-=Q@(Q.T@r); q,e,rr,_=p.solve(); s2=max(1.,(rr**2).sum()/max(1,len(rr)-len(q))); N=X.T@X/s2; v=X.T@r/s2; k=None; o=np.zeros(3+X.shape[1])
    if off is not None: o_=np.r_[p.W(np.r_[off[p.k],np.zeros(2*p.ngp)])[:,0],0.]; o_-=Q@(Q.T@o_); o_-=Q@(Q.T@o_); o=np.r_[r@o_/s2,o_@o_/s2,np.median(off/1),X.T@o_/s2]
    if rng is not None:
        n=len(p.t); g=np.empty(n,int); nG=p.nG; t=p.t[:nG]; g[:nG]=np.cumsum(np.r_[0,np.diff(t)>.5]) if nG else 0; g[nG:]=p.grp[nG:]+(g[:nG].max()+1 if nG else 0); w=rr[:len(z)]; S=np.ones((NF,len(w))); S[:,:n]=rng.choice([-1.,1.],(NF,g.max()+1))[:,g]; k=((S*w)@X/s2).astype('f4'); ko=((S*w)@o_/s2).astype('f4') if off is not None else None; k=(k,ko)
    return N,v,k,p.ngdrop+p.ntdrop,p.f,o
def objs(b,srcs):
    for src in srcs:
        if not os.path.exists(f'{src}b{b:02d}.npz'): continue
        J.JD=src; Z=J.Bin(b); med=np.array([np.median(np.abs(Z.gh[Z.ga[i]:Z.ga[i+1],4:6]).max(1)) if Z.ga[i+1]>Z.ga[i]+5 else np.nan for i in range(len(Z.rec))])
        for i in np.flatnonzero((np.diff(Z.a)>=12)&(np.diff(Z.ga)>=25)&(np.diff(Z.ma)>0)&(med<=3)): yield Z.get(i)
def reduce(b,srcs,out,B,X0=None):      # X0: number -> (solved mass, solved mass of the injected data)
    rng=np.random.default_rng(b); O={k:[] for k in ('I','b','tg','gm','enc','v1','null','q','voff','koff','onull')}; NN=[];N1=[]; t0=time.time()
    for d in objs(b,srcs):
        ids=d['mc'][:,0].astype(int); x=np.array([xinj(a) if a%DE.TW in B else 0. for a in ids]); y0,y1=np.array([(X0 or {}).get(a,(0.,0.)) for a in ids]).reshape(-1,2).T; put=lambda y:dict(d,R=d['R']+d['M']@y,h=np.c_[d['h'][:,:4],d['h'][:,4:6]+d['gM']@y,d['h'][:,6:]])
        try: A=red(put(-y0) if X0 else d,x>0,rng,offset(d))
        except Exception: continue
        if A is None: continue
        try: I=red(put(x-y1),x>0)
        except Exception: I=None
        if X0: A=(A[0],A[1]+A[0]@y0,*A[2:]); I=(I[0],I[1]+I[0]@y1,*I[2:]) if I else None
        n=len(ids); O['I']+=ids.tolist(); O['voff']+=A[5][3:].tolist(); O['koff'].append([d['num'],np.nanmedian(d['g']),A[5][0]+(A[5][3:]@y0 if X0 else 0.),A[5][0]+A[5][3:]@(x+(y0 if X0 else 0.)),A[5][1],A[5][2]]); O['onull'].append(A[2][1]); O['gm']+=d['mc'][:,1].tolist(); O['tg']+=[d['num']]*n; O['b']+=A[1].tolist(); O['enc']+=d['mc'][:,2:5].tolist(); O['v1']+=(I[1] if I else np.full(n,np.nan)).tolist(); O['null'].append(A[2][0].T); O['q']+=[[A[3],A[4],I[3] if I else -1,I[4] if I else -1]]*n; NN.append(A[0].ravel()); N1.append((I[0] if I else np.full((n,n),np.nan)).ravel())
    O['null']=np.concatenate(O['null']); np.savez(out+'.tmp.npz',N=np.concatenate(NN),N1=np.concatenate(N1),**{k:np.array(v) for k,v in O.items()}); os.rename(out+'.tmp.npz',out); print('reduced',b,len(NN),'targets',len(O['I']),'columns',round(time.time()-t0),'s',flush=True)
def one(b,W,TT,out,tmp,B,lim=None,X0=None):
    f0=f'data/solarsystem/fit/b{b:02d}.npz'; real=np.load; rec=real(f0)['rec']; sub=rec[np.isin(rec[:,1],list(W))&(rec[:,3]>0)][:lim]; ids=[int(a) for a in sub[:,0]]; os.makedirs(tmp,exist_ok=True); f1=f'{tmp}b{b:02d}.npz'
    Jn.OUT=tmp; ob,jj=objects,joint; Jn.np.load=lambda f,*a,**kw: dict(rec=sub) if f==f0 else real(f,*a,**kw); Jn.objects=lambda q: ob(q,ids=ids); Jn.joint=lambda *a,**kw: jj(*a,force=W[int(a[4])],**kw)
    try: Jn.main(b,TT)
    finally: Jn.np.load=real; Jn.objects=ob; Jn.joint=jj
    print('joint file',round(time.time()-T0_),flush=True); reduce(b,(tmp,),out,B,X0)
    if os.path.exists(out): os.remove(f1)
def init():
    J.REF=refmass(); J.REF.update({k+DE.TW:v for k,v in list(J.REF.items())}); return DE.bodies()
if __name__=='__main__':
    T0_=time.time()
    if sys.argv[1]=='test':
        B=init(); W=targets(); TT=setup(); print('targets',len(W),'columns',sum(map(len,W.values())),'setup',round(time.time()-T0_),flush=True); one(int(sys.argv[2]),W,TT,f'{DD}test.npz',DD+'jt/',B,int(sys.argv[3])); sys.exit()
    k,nw=int(sys.argv[2]),int(sys.argv[3]); B=init()
    if sys.argv[1]=='gen':
        for b in range(20):
            if b%nw==k and not os.path.exists(f'{DD}g{b:02d}.npz'): reduce(b,('data/solarsystem/joint/','data/solarsystem/rep/'),f'{DD}g{b:02d}.npz',B)
        sys.exit()
    if sys.argv[1]=='gen2':
        z=np.load(DD+'sol_g.npz'); X0={int(a):(u,w) for a,u,w in zip(z['keep'],z['x'],z['x1'])}
        for b in ([int(sys.argv[4])] if len(sys.argv)>4 else range(20)):
            if b%nw==k and not os.path.exists(f'{DD}h{b:02d}.npz'): reduce(b,('data/solarsystem/joint/','data/solarsystem/rep/'),f'{DD}h{b:02d}.npz',B,X0)
        sys.exit()
    while not all(os.path.exists(f'{DD}e{b:02d}.npy') for b in range(20)): time.sleep(30)
    W=targets(); TT=setup(); z=np.load(DD+'sol_h.npz'); X0={int(a):(u,w) for a,u,w in zip(z['keep'],z['x'],z['x1'])}; print('targets',len(W),'columns',sum(map(len,W.values())),flush=True)
    for b in range(20):
        if b%nw==k and not os.path.exists(f'{DD}m{b:02d}.npz'): one(b,W,TT,f'{DD}m{b:02d}.npz',DD+f'j{k}/',B,X0=X0)
