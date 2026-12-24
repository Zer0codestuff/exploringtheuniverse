"""Joint orbits: Gaia tracks plus isolated tracklets of the MPC, full perturbations (Sun, planets, Moon). unk_link.py grow ID[,ID..][+TRK:STATION..] [-shift DAYS]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_orb as U,unk_fit as F,response as Q,ephem as E; D=U.D; I=D+'itf/'; AS=U.AS; Z=np.zeros(3); _t=None
def uv(r,d): r,d=np.radians(r),np.radians(d); return np.array([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]).T
_tc={}
def table(shift=0.):
    global _t
    if shift in _tc: return _tc[shift]
    if _t is None:
        t=pd.read_parquet(I+'trk.parquet'); t=t[(t.t1-t.t0>.003)&(t.st!='258')]; t['tid']=t.index; x=pd.read_parquet(D+'vel_type5.parquet'); c=pd.read_csv(D+'census.csv').set_index('source_id'); x=x[x.source_id.map(c.cls).str.contains('mover|moving')]; a=x.groupby('source_id').first(); b=x.groupby('source_id').last(); g=pd.DataFrame(dict(trk=a.index.astype(str),st='258',n=0,t=(a.t+b.t).values/2,t0=a.t.values,t1=b.t.values,ra0=a.ra.values,dec0=a.dec.values,ra1=b.ra.values,dec1=b.dec.values,mag=c.G.reindex(a.index).values,tid=a.index)); _t=pd.concat([t,g],ignore_index=True)
    t=_t.copy(); t['t0']+=shift; t['t1']+=shift; _tc.clear(); _tc[shift]=t.sort_values('t0').reset_index(drop=True); return _tc[shift]
_obs=None
def itfobs(tid):
    global _obs
    if _obs is None: _obs=pd.read_parquet(I+'obs.parquet').set_index('id')
    return _obs.loc[[tid]]
class Set:
    def __init__(s): s.t=[];s.o=[];s.u=[];s.p=[];s.q=[];s.sp=[];s.sq=[];s.lab=[]
    def gaia(s,ids):
        g=F.load(ids); a,d,P=np.radians(g.ra.values),np.radians(g.dec.values),np.radians(g.position_angle_scan.values)[:,None]; e1=np.c_[-np.sin(a),np.cos(a),0*a]; e2=np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]; s.add(E.tcb2tdb(g.epoch.values),g[['x_gaia','y_gaia','z_gaia']].values/E.K,uv(g.ra.values,g.dec.values),e1*np.sin(P)+e2*np.cos(P),-e1*np.cos(P)+e2*np.sin(P),np.concatenate([U.salof(x) for _,x in g.groupby('source_id',sort=False)]) if len(ids)>1 else U.salof(g),np.full(len(g),.6),[f'G{x}' for x in g.source_id]); return s
    def ground(s,tid,sig=.5,shift=0.):
        g=itfobs(tid); t=g.t.values+shift; o=np.array([Q.planets(x)[3] for x in t])+Q.topo(g.st.tolist(),t); a,d=np.radians(g.ra.values),np.radians(g.dec.values); s.add(t,o,uv(g.ra.values,g.dec.values),np.c_[-np.sin(a),np.cos(a),0*a],np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],np.full(len(g),sig),np.full(len(g),sig),[f'{a}:{b}' for a,b in zip(g.trk,g.st)]); return s
    def add(s,*v):
        for k,x in zip(('t','o','u','p','q','sp','sq','lab'),v): getattr(s,k).append(np.asarray(x))
    def arr(s): return [np.concatenate(x) for x in (s.t,s.o,s.u,s.p,s.q,s.sp,s.sq,s.lab)]
ST=np.r_[np.full(3,1e-6),np.full(3,1e-8)]
def sky(Y,t0,t,o):
    tu,iu=np.unique(t,return_inverse=True); X=Q.prop(t0,Y,np.zeros((len(Y),3)),tu)[iu]; d=X[:,:,:3]-o[:,None]; r=np.linalg.norm(d,axis=2)
    for _ in range(2): d=X[:,:,:3]-(r/U.C)[:,:,None]*X[:,:,3:]-o[:,None]; r=np.linalg.norm(d,axis=2)
    u=d/r[:,:,None]                                  # light bending by the Sun (finite distance): DR4 positions contain it, 4 to 10 mas
    if BEND: S=np.array([Q.planets(x)[0] for x in tu])[iu]; h=o-S; ro=np.linalg.norm(h,axis=1); e=(h/ro[:,None])[:,None]; q=X[:,:,:3]-S[:,None]; q=q/np.linalg.norm(q,axis=2)[:,:,None]; g=2*9.8706e-9/ro[:,None]/(1+(q*e).sum(2)); u=u+g[:,:,None]*((u*q).sum(2)[:,:,None]*e-(e*u).sum(2)[:,:,None]*q); u/=np.linalg.norm(u,axis=2)[:,:,None]
    return u,r
BEND=True
def solve(S,y,t0,it=12,verbose=False):
    t,o,u,p,q,sp,sq,lab=S.arr(); best=None; lam=1e-6; w=lambda y:np.vstack([y,y+np.diag(ST)])
    def lin(y): D_,r=sky(w(y),t0,t,o); f=lambda k:np.r_[((D_[:,k]-u)*p).sum(1)*AS/sp,((D_[:,k]-u)*q).sum(1)*AS/sq]; r0=f(0); return r0,np.stack([f(k+1)-r0 for k in range(6)],1)
    r,J=lin(y); c=r@r
    for k in range(it):
        dg=np.sqrt((J**2).sum(0)); dx=-np.linalg.lstsq(np.vstack([J/dg,np.sqrt(lam)*np.eye(6)]),np.r_[r,np.zeros(6)],rcond=None)[0]/dg; yn=y+dx*ST
        try: rn,Jn=lin(yn); cn=rn@rn
        except Exception: cn=np.inf
        if cn<c: done=c-cn<.001 and lam<1e-15; y,r,J,c=yn,rn,Jn,cn; lam=max(lam/100,1e-18)   # stop only when the damping is off: else the weak direction of a short arc stalls
        else: lam*=30; done=lam>1e6
        if done: break
    dg=np.sqrt((J**2).sum(0)); W=np.linalg.pinv(J/dg,rcond=1e-14); C=(W@W.T)/dg[:,None]/dg[None]; return dict(y=y,t0=t0,C=C,chi2=c,dof=len(r)-6,res=r,lab=lab,t=t,sp=np.r_[sp,sq])
def start(ids):
    o=F.refine(F.load(ids)); t0=float(E.tcb2tdb(np.array([o['t0']]))[0]); P=Q.planets(t0); v=(Q.planets(t0+.5)[0]-Q.planets(t0-.5)[0]); return np.r_[o['Y'][:3]+P[0],o['Y'][3:]+v],t0
def elems(s,n=0):
    P=Q.planets(s['t0'])[0]; v=(Q.planets(s['t0']+.5)[0]-Q.planets(s['t0']-.5)[0]); Y=s['y'][None]; 
    if n: Y=np.random.default_rng(0).multivariate_normal(np.zeros(6),s['C'],n,method='svd')*ST+Y
    return U.elem(Y-np.r_[P,v])
def show(s):
    e=elems(s).iloc[0]; x=elems(s,2000); return 'chi2 %.0f/%d '%(s['chi2'],s['dof'])+' '.join('%s %.4f+-%.4f'%(k,e[k],x[k].std()) for k in ('a','e','i','q'))+' arc %.1f d'%np.ptp(s['t'])
def predict(s,t,o):
    Y=np.vstack([s['y'],s['y']+np.diag(ST)]); d,r=sky(Y,s['t0'],t,o); return d[:,0],d[:,1:]-d[:,:1],r[:,0]
def cand(s,T,W,used,maxsig=1800.,G=None):
    """tracklets inside the predicted error ellipse"""
    k=T[(T.t0>s['t'].min()-W)&(T.t0<s['t'].max()+W)&~T.tid.isin(used)]; g=np.arange(max(s['t'].min()-W,k.t0.min())-1,min(s['t'].max()+W,k.t0.max())+2,1.) if len(k) else []
    if len(k)==0: return pd.DataFrame()
    o=np.array([Q.planets(x)[3] for x in g]); c,J,r=predict(s,g,o); from scipy.interpolate import CubicSpline as CS; f=CS(g,c); fJ=CS(g,J); sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J))*AS; fs=CS(g,sg)
    u=uv(k.ra0.values,k.dec0.values); m=f(k.t0.values); sep=np.linalg.norm(u-m,axis=1)*AS; ss=fs(k.t0.values); w=(sep<4*ss+60)&(ss<maxsig); k=k[w].copy(); 
    if len(k)==0: return k
    gx=lambda st,t,t_: np.array([Q.planets(x)[3] for x in t])+np.where((st=='258')[:,None],0,Q.topo(st.tolist(),t))
    o0,o1=gx(k.st.values,k.t0.values,0),gx(k.st.values,k.t1.values,0)
    if (k.st=='258').any():
        gt=pd.read_parquet(D+'type5.parquet',columns=['source_id','epoch','x_gaia','y_gaia','z_gaia']).sort_values('epoch')
        for h in np.flatnonzero(k.st.values=='258'):
            z=gt[gt.source_id==k.tid.values[h]]; 
            for oo,tt in ((o0,k.t0.values[h]),(o1,k.t1.values[h])): oo[h]=z[['x_gaia','y_gaia','z_gaia']].values[np.abs(z.epoch.values-tt).argmin()]/E.K
    c0,J0,r0=predict(s,k.t0.values,o0); c1,J1,_=predict(s,k.t1.values,o1); u0,u1=uv(k.ra0.values,k.dec0.values),uv(k.ra1.values,k.dec1.values); R=[]
    for h in range(len(k)):
        e1=np.cross([0,0,1.],c0[h]); e1/=np.linalg.norm(e1); e2=np.cross(c0[h],e1); B=np.r_[[e1],[e2]]; d=B@(u0[h]-c0[h])*AS; A=B@J0[h].T*AS; V=A@s['C']@A.T; dv=B@((u1[h]-u0[h])-(c1[h]-c0[h]))*AS; Av=B@(J1[h]-J0[h]).T*AS; Vv=Av@s['C']@Av.T; w,_=np.linalg.eigh(V); R.append((d[0],d[1],np.sqrt(w[1]),np.sqrt(max(w[0],0)),d@np.linalg.solve(V+np.eye(2)*.6**2,d),dv@np.linalg.solve(Vv+np.eye(2)*.7**2,dv),r0[h]))
    k[['dx','dy','smaj','smin','x2','v2','rho']]=R; return k[(k.x2<20)&(k.v2<20)].sort_values('smaj')
def grow(ids,trk=(),shift=0.,verb=True,maxsig=600.,WW=(10,20,40,80,160,400,900,2500),init=None):
    T=table(shift); p=print if verb else (lambda *a,**k:None)
    if init: S,s,used,acc=init
    else: S=Set().gaia(ids); used=set(ids); y,t0=start(ids); s=solve(S,y,t0); acc=[]
    p(ids,show(s))
    def put(r):
        if r.st=='258': S.gaia([int(r.tid)])
        else: S.ground(int(r.tid),shift=shift)
        used.add(r.tid)
    for W in WW:
        while True:
            k=cand(s,T,W,used,maxsig)
            if len(k)==0: break
            new=False
            for _,r in k.iterrows():
                n=len(S.t); old=(list(S.t),); put(r)
                try: z=solve(S,s['y'],s['t0'])
                except Exception: z=None
                m=len(S.t[-1]); g=z is not None and (z['chi2']-s['chi2']<6*m if r.st!='258' else z['chi2']-s['chi2']<4*m)
                p('  %s %s:%s dt %.1f d off (%.1f, %.1f) sig %.1f x %.1f chi2 pos %.1f rate %.1f mag %.1f | joint +%.1f for %d obs'%('ADD' if g else 'no ',r.trk,r.st,r.t0-s['t0'],r.dx,r.dy,r.smaj,r.smin,r.x2,r.v2,r.mag,(z['chi2']-s['chi2']) if z else np.nan,m),flush=True)
                if g: s=z; acc.append((r.trk,r.st,r.t0-shift,r.dx,r.dy,r.smaj,r.smin,r.x2,r.mag)); new=True; break
                for a in ('t','o','u','p','q','sp','sq','lab'): getattr(S,a).pop()
            if not new: break
        if acc and W==WW[-1]: p('  ',show(s))
    p('  FINAL',len(acc),'accepted',show(s)); return s,acc
if __name__=='__main__':
    sh=float(sys.argv[sys.argv.index('-shift')+1]) if '-shift' in sys.argv else 0.
    for a in sys.argv[2:]:
        if a=='-shift': break
        grow([int(x) for x in a.split(',')],shift=sh)
