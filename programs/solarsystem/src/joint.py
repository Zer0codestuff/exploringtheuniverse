"""Joint pass 1995 to 2026: Gaia DR4 transits plus all ground CCD astrometry of the MPC, one trajectory with all encounters above 10 km.
Everything is linear around the first-pass orbit, so later scans never integrate again.  joint.py k nw -> data/solarsystem/joint/bXX.npz"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from longtab import *
from pass2 import strengths,update_gm,U
import core3 as K2, pandas as pd, erfa
AS=206264.80624709636
OBS=np.dtype([('t','f8'),('ra','i4'),('de','i4'),('num','i4'),('mag','f4'),('st','u2'),('cat','S1'),('typ','S1'),('band','S1'),('note','S1'),('ast','S1'),('pad','S1')])
LEAP=np.array([(1994,7,1,29),(1996,1,1,30),(1997,7,1,31),(1999,1,1,32),(2006,1,1,33),(2009,1,1,34),(2012,7,1,35),(2015,7,1,36),(2017,1,1,37)])
LT=np.array([erfa.cal2jd(int(a),int(b),int(c))[1]-55197. for a,b,c,_ in LEAP]); LV=LEAP[:,3].astype(float)
def code(s): d=lambda c:(ord(c)-48 if c.isdigit() else ord(c)-55); return (d(s[0])*36+d(s[1]))*36+d(s[2])
def uncode(k): d=lambda x:chr(48+x) if x<10 else chr(55+x); return d(k//1296)+d(k//36%36)+d(k%36)
class Ground:
    def __init__(s):
        s.par=np.full((50000,3),np.nan)
        for l in open('data/solarsystem/cat/ObsCodes.html'):
            try: s.par[code(l[:3])]=(np.radians(float(l[4:13])),float(l[13:21]),float(l[21:30]))
            except (ValueError,TypeError,IndexError): pass
        s.par[s.par[:,1]==0]=np.nan
        g=np.arange(T0-10,T1+10,2.5); tt=55197+g; pn=erfa.pnm06a(2400000.5,tt); s.g0=g[0]; s.pn=pn.copy(); era=erfa.era00(2400000.5,tt); s.ee=(erfa.gst06a(2400000.5,tt,2400000.5,tt)-era+np.pi)%(2*np.pi)-np.pi; s.ee=np.unwrap(s.ee)
        B=np.array([l.split() for l in open('data/solarsystem/mpcbulk/debias/bias.dat') if not l.startswith('!') and len(l.split())==104],float); assert len(B)==49152; cats='abcdegijlmnopqrtuvwLNQRSUY'; s.bias=np.zeros((128,49152,4),'f4')
        for i,c in enumerate(cats): s.bias[ord(c)]=B[:,4*i:4*i+4]
        s.obs=None
    def open(s,fn='data/solarsystem/mpcbulk/obs.bin'):
        s.obs=np.memmap(fn,OBS,mode='r'); ix=fn+'.idx.npy'
        if not os.path.exists(ix):
            n=np.concatenate([np.asarray(s.obs['num'][a:a+4000000]) for a in range(0,len(s.obs),4000000)]); m=n.max()+2; c=np.bincount(n,minlength=m); assert (np.diff(n)>=0).all(); np.save(ix,np.r_[0,np.cumsum(c)])
        s.ix=np.load(ix)
    def get(s,num):
        if num+1>=len(s.ix): return None
        d=np.array(s.obs[s.ix[num]:s.ix[num+1]]); d=d[(d['t']>T0+30)&(d['t']<T1-20)&np.isfinite(s.par[d['st'],0])]
        # drop exact duplicates
        if len(d): _,k=np.unique(np.c_[np.round(d['t']*1e5),d['st']],axis=0,return_index=True); d=d[k]
        return d
@nb.njit(cache=True)
def ringpix(ra,de,ns=64):
    z=np.sin(de); za=abs(z); tt=(ra%(2*np.pi))/(np.pi/2)
    if za<=2/3:
        a=ns*(.5+tt); b=ns*z*.75; jp=int(a-b); jm=int(a+b); ir=ns+1+jp-jm; ks=1-(ir&1); ip=((jp+jm-ns+ks+1)//2)%(4*ns); return 2*ns*(ns-1)+(ir-1)*4*ns+ip
    tp=tt-int(tt); t=ns*np.sqrt(3*(1-za)); jp=int(tp*t); jm=int((1-tp)*t); ir=jp+jm+1; ip=int(tt*ir)%(4*ir)
    return 2*ir*(ir-1)+ip if z>0 else 12*ns*ns-2*ir*(ir+1)+ip
@nb.njit(cache=True)
def gobs(tu,leap,ra,de,st,cat,par,g0,pn,ee,bias,ear,evel,sund,T0_,h,k0,X0,V0,F,Y0,W0,FY,R,P):
    x=np.zeros(3); NC=P.shape[2]; Y=np.zeros((3,NC)); xo=np.zeros(3)
    for i in range(len(tu)):
        tt=tu[i]+(leap[i]+32.184)/86400; tcb=tt+(1.550519768e-8*(E.JD0-2443144.5003725+tt)+6.55e-5/86400)
        pr=par[st[i]]; q=(tt-g0)/2.5; a=int(q); f=q-a; era=2*np.pi*(0.7790572732640+1.00273781191135448*(tu[i]+E.JD0-2451545.0)); th=era+(1-f)*ee[a]+f*ee[a+1]+pr[0]
        o0=pr[1]*np.cos(th)*6378.137/E.AU;o1=pr[1]*np.sin(th)*6378.137/E.AU;o2=pr[2]*6378.137/E.AU
        for d in range(3):
            xo[d]=ear[i,d]+evel[i,d]*(tcb-tt)
            for e_,oo in ((0,o0),(1,o1),(2,o2)): xo[d]+=((1-f)*pn[a,e_,d]+f*pn[a+1,e_,d])*oo
        r_=ra[i];d_=de[i]; b=bias[cat[i],ringpix(r_,d_)]; dy=(tt-(-3652.5))/365.25
        tau=.01
        for _ in range(3): k,thh,hh=K2.dense(tcb-tau,T0_,h,k0,X0,V0,F,x); e0=x[0]-xo[0];e1=x[1]-xo[1];e2=x[2]-xo[2]; D=np.sqrt(e0*e0+e1*e1+e2*e2); tau=D/E.C_AUD
        K2.densey(k,thh,hh,Y0,W0,FY,Y); ca,sa,cd,sd=np.cos(r_),np.sin(r_),np.cos(d_),np.sin(d_)
        R[i,0]=-(-sa*e0+ca*e1)/D*AS-(b[0]+dy*b[2]/1000); R[i,1]=(0-(-sd*ca*e0-sd*sa*e1+cd*e2)/D)*AS-(b[1]+dy*b[3]/1000)
        for c in range(NC): P[i,0,c]=(-sa*Y[0,c]+ca*Y[1,c])/D*AS; P[i,1,c]=(-sd*ca*Y[0,c]-sd*sa*Y[1,c]+cd*Y[2,c])/D*AS
@nb.njit(cache=True)
def normal(t,st,R,P,s1,win):
    """normal points: same station within win days. s1: single-observation sigma. Returns rows t, st, n, nights, R(2), rms(2), P(2,NC)"""
    n=len(t); used=np.zeros(n,nb.b1); NC=P.shape[2]; out=np.zeros((n,8)); PP=np.zeros((n,2,NC)); m=0; ii=np.zeros(n,np.int64)
    for i in range(n):
        if used[i]: continue
        k=0
        for j in range(i,n):
            if t[j]-t[i]>win: break
            if st[j]==st[i] and not used[j]: used[j]=True; ii[k]=j; k+=1
        g=ii[:k]; m0=np.median(R[g,0]);m1=np.median(R[g,1]); w=0;r0=0.;r1=0.;q0=0.;q1=0.;tt=0.;ln=-1e9;nn=0; s=s1[st[i]]
        for j in g:
            if abs(R[j,0]-m0)>4*s or abs(R[j,1]-m1)>4*s: continue
            w+=1;r0+=R[j,0];r1+=R[j,1];q0+=R[j,0]**2;q1+=R[j,1]**2;tt+=t[j]; PP[m]+=P[j]
            if t[j]-ln>.5: nn+=1; ln=t[j]
        if w==0: continue
        PP[m]/=w; r0/=w;r1/=w; out[m]=np.array([tt/w,float(st[i]),float(w),float(nn),r0,r1,np.sqrt(max(0.,q0/w-r0*r0)),np.sqrt(max(0.,q1/w-r1*r1))]); m+=1
    return out[:m],PP[:m]
S1=np.full(50000,.5)
for c_,v_ in {'F51':.13,'F52':.13,'W84':.1,'I41':.2,'T05':.2,'T08':.2,'M22':.2,'W68':.2,'G96':.25,'V06':.25,'703':.6,'645':.15,'691':.35,'704':.8,'568':.15,'309':.15,'644':.4,'699':.7,'C51':9,'V00':.25,'X05':.1}.items(): S1[code(c_)]=v_
class LLib:
    def __init__(s,T):
        s.L=np.load(D+'lib.npy',mmap_mode='r'); s.d=pd.read_parquet('data/solarsystem/eph/lib.parquet'); s.num=s.d.number.values.astype(int); s.gm=s.d.gm.values.copy(); s.T=T
        s.Pm=np.ascontiguousarray(np.moveaxis(.5*(np.asarray(T.ast[K.S-1::K.S][np.maximum(0,np.arange(T.n)-1)])+np.asarray(T.ast[::K.S])),0,1)); s.Vm=np.gradient(s.Pm,T.h,axis=1)
        s.idm=T.ids-2000000; s.gmm=T.gma.copy(); s.gmm_enc=np.where(s.idm>90000,0,T.gma); fn=D+'libpv.npy'
        if not os.path.exists(fn): np.save(fn+'.tmp.npy',np.array(s.L[:,:,:6])); os.rename(fn+'.tmp.npy',fn)
        pv=np.load(fn,mmap_mode='r'); s.Pl=np.lib.stride_tricks.as_strided(pv,(pv.shape[0],pv.shape[1],3),pv.strides,writeable=False); s.Vl=np.lib.stride_tricks.as_strided(pv[:,:,3:],(pv.shape[0],pv.shape[1],3),pv.strides,writeable=False); s.W={}
        for hh in (8.,2.):
            m=int(round(T.h/hh)); th=((np.arange(m)[:,None]+K.c_[None])*hh/T.h).ravel(); p=np.array([th**(k+2)/((k+1)*(k+2)) for k in range(K.S)]).T; s.W[hh]=(th,p@K.L_)
    def nodes(s,idx,hh):
        th,W=s.W[hh]; n=s.T.n; out=np.zeros((n*len(th),len(idx),3)); H=s.T.h
        for a,i in enumerate(idx):
            c=np.array(s.L[i]); F=c[:,6:].reshape(n,K.S,3); out[:,a]=(c[:,None,:3]+th[None,:,None]*H*c[:,None,3:6]+H*H*np.einsum('tj,kjd->ktd',W,F)).reshape(-1,3)
        return out
EX0=np.zeros((1,0,3));GX0=np.zeros(0);CM0=np.zeros(0,dtype=np.int64); TWIN=10**7
def joint(o,x,v,tg,num,T,T2,L,G,dobs,ng=np.zeros(3),win=12.,agg=True,force8=False,force=()):
    k0=int(round((tg-T.t0)/T.h)); n=T.n; sk=np.flatnonzero(L.idm==num); sk=int(sk[0]) if len(sk) else -1
    if not hasattr(T,'d9'): T.d9=(np.zeros((n,3,9)),np.zeros((n,3,9)),np.zeros((n,K.S,3,9)))
    K2.integrate(x,v,k0,0,n,T.h,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,sk,np.zeros(3),0,EX0,GX0,CM0,9,False,T.X0,T.V0,T.F,*T.d9)
    X=T.X0.copy();V=T.V0.copy(); X[:k0]=T.X0[:k0]-T.h*T.V0[:k0]+.5*T.h**2*T.F[:k0,4]; V[:k0]=T.V0[:k0]-T.h*T.F[:k0,4]
    if not np.isfinite(X).all(): return None
    rp=np.sqrt(((X-T.sun[::K.S])**2).sum(1)).min(); nm,nl=len(L.gmm),len(L.gm); s1,b1,t1=np.zeros(nm),np.zeros(nm),np.zeros(nm); s2,b2,t2=np.zeros(nl),np.zeros(nl),np.zeros(nl)
    strengths(X,V,L.Pm,L.Vm,L.gmm_enc,T.h,0,n,s1,b1,t1); strengths(X,V,L.Pl,L.Vl,L.gm,T.h,0,n,s2,b2,t2); s1*=U; s2*=U
    if sk>=0: s1[sk]=0
    s2[L.num==num]=0; ie=np.argsort(-s2)[:25]; ie=ie[s2[ie]>3e-7]; cx=[a for a in range(len(ie)) if s2[ie[a]]>1.5e-6][:7]; im=[i for i in np.argsort(-s1)[:7] if s1[i]>3e-6]
    if len(force):   # mass columns for chosen bodies whatever their strength
        im=list(im)+[i for i in np.flatnonzero(np.isin(L.idm,force)) if i not in im and s1[i]>1e-7]; fi=[i for i in np.flatnonzero(np.isin(L.num,force)) if s2[i]>1e-7]
        ie=np.array(list(ie)+[i for i in fi if i not in ie],dtype=int); cx=cx+[a for a in range(len(ie)) if ie[a] in fi and a not in cx]
    tw=[]   # fake twins (number + 1e7): the trajectory of the body 40 days early, a millionth of its mass, columns rescaled below
    for q in [int(f)-TWIN for f in force if f>=TWIN]:
        m_=np.flatnonzero(L.idm==q); l_=np.flatnonzero(L.num==q); main_=len(m_)>0
        if not main_ and not len(l_): continue
        i=int(m_[0] if main_ else l_[0]); p_,v_,g_=(L.Pm[i],L.Vm[i],L.gmm[i]) if main_ else (L.Pl[i],L.Vl[i],L.gm[i]); s3,b3,t3=np.zeros(1),np.zeros(1),np.zeros(1)
        strengths(X,V,np.ascontiguousarray(np.roll(p_,5,0))[None],np.ascontiguousarray(np.roll(v_,5,0))[None],np.array([g_]),T.h,0,n,s3,b3,t3)
        if s3[0]*U>1e-7: tw.append((q,main_,i,g_,s3[0]*U,b3[0],t3[0]))
    sb=[(z[4],z[5]) for z in tw]+[(s1[i],b1[i]) for i in range(nm) if s1[i]>8e-7]+[(s2[i],b2[i]) for i in ie]; hh=2. if (rp<1.6 or any(b_<0.008 and q_>1e-6 or b_<0.002 for q_,b_ in sb)) and not force8 else 8.; TT=T if hh==8. else T2; r=int(round(T.h/hh))
    ex=L.nodes(ie,hh); gmx=L.gm[ie]; cm=np.array(im+[nm+a for a in cx]+[nm+len(ie)+a for a in range(len(tw))],dtype=np.int64); NC=9+len(cm)
    if tw:
        rn=5*r*K.S; ex=np.concatenate([ex]+[np.roll(np.asarray(TT.ast[:,z[2]]) if z[1] else L.nodes([z[2]],hh)[:,0],rn,0)[:,None] for z in tw],1); gmx=np.r_[gmx,[z[3]*1e-6 for z in tw]]
    if not hasattr(TT,'yb'): TT.yb={}
    if NC not in TT.yb: TT.yb[NC]=(np.zeros((TT.n,3,NC)),np.zeros((TT.n,3,NC)),np.zeros((TT.n,K.S,3,NC)))
    Y0,W0,FY=TT.yb[NC]; kk=k0*r
    K2.integrate(x,v,kk,0,TT.n,hh,TT.sun,TT.vsun,TT.pl,E.GMPL,TT.ast,TT.gma,sk,ng,0,ex,gmx,cm,NC,True,TT.X0,TT.V0,TT.F,Y0,W0,FY)
    R=np.zeros(o.nt); sg=np.zeros(o.nt); P=np.zeros((o.nt,NC+1)); geo=np.zeros((o.nt,7)); nu=np.zeros(o.nt,np.int64)
    K2.observe(o.nt,o.ts,o.t,o.ra,o.de,o.pa,o.w,o.ss,o.xg,o.xsun,TT.t0,hh,kk,TT.X0,TT.V0,TT.F,Y0,W0,FY,True,R,sg,P,geo,nu)
    cols=[(int(L.idm[i]),float(L.gmm[i]),s1[i],b1[i],T.t0+t1[i]) for i in im]+[(int(L.num[ie[a]]),float(L.gm[ie[a]]),s2[ie[a]],b2[ie[a]],T.t0+t2[ie[a]]) for a in cx]+[(z[0]+TWIN,float(z[3]),z[4],z[5],T.t0+z[6]) for z in tw]
    if tw: P[:,NC-len(tw):NC]*=1e6
    gr=None
    if dobs is not None and len(dobs):
        tu=dobs['t']; lp=LV[np.searchsorted(LT,tu,side='right')-1]; tt=tu+(lp+32.184)/86400; _,_,ea,ev=T.eph.sunearth(tt); st=dobs['st'].astype(np.int64); ca=np.frombuffer(dobs['cat'].tobytes(),'u1').astype(np.int64)&127
        GR=np.zeros((len(tu),2)); GP=np.zeros((len(tu),2,NC)); gobs(tu,lp,dobs['ra']/1e3/AS,dobs['de']/1e3/AS,st,ca,G.par,G.g0,G.pn,G.ee,G.bias,ea.T.copy(),ev.T.copy(),0.,TT.t0,hh,kk,TT.X0,TT.V0,TT.F,Y0,W0,FY,GR,GP)
        if tw: GP[:,:,NC-len(tw):NC]*=1e6
        gr=(tu,st,GR,GP,dobs) if not agg else normal(tu,st,GR,GP,S1,win)
    return R,sg,P,geo,nu,cols,hh,len(ie),gr
def setup(obs='data/solarsystem/mpcbulk/obs.bin'):
    T=LTab(8.);T2=LTab(2.);L=LLib(T); ref=update_gm(T,T2,L); G=Ground(); G.open(obs); return T,T2,L,ref,G
OUT='data/solarsystem/joint/'
def main(b,TT):
    out=f'{OUT}b{b:02d}.npz'
    if os.path.exists(out) or not os.path.exists(f'data/solarsystem/fit/b{b:02d}.npz'): return
    T,T2,L,ref,G=TT; rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; ok=(rec[:,3]>0)&(rec[:,1]>0); pos={int(s):i for i,s in enumerate(rec[:,0]) if ok[i]}
    A=[[] for _ in range(8)]; mc=[]; mp=[]; gi=[];gh=[];gp=[];gm_=[]; inf=np.zeros((len(rec),3)); t0=time.time(); n=0
    for s,m,q in objects(b):
        i=pos.get(int(s))
        if i is None: continue
        r=rec[i]; num=int(r[1]); o=mk(T.eph,q)
        try: w=joint(o,r[10:13].copy(),r[13:16].copy(),r[9],num,T,T2,L,G,G.get(num))
        except Exception as ex: print('fail',b,num,repr(ex)[:100],flush=True); continue
        if w is None: continue
        R,sg,P,geo,nu,cols,hh,ne,gr=w; n+=1; inf[i]=hh,ne,0 if gr is None else len(gr[0]); gm=np.array([o.g[o.ts[a]] for a in range(o.nt)])
        for a,x in enumerate((np.full(o.nt,i,np.int32),R,sg.astype('f4'),np.c_[P[:,:9],P[:,-1]].astype('f4'),geo,nu.astype('i1'),gm.astype('f4'),o.tid)): A[a].append(x)
        for a,c in enumerate(cols): mc.append((i,)+c); mp.append(P[:,9+a].astype('f4'))
        if gr is not None:
            gi.append(np.full(len(gr[0]),i,np.int32)); gh.append(gr[0]); gp.append(gr[1][:,:,:9].astype('f4'))
            for a in range(len(cols)): gm_.append(gr[1][:,:,9+a].astype('f4'))
        if n%1000==0: print(b,n,round(time.time()-t0),flush=True)
    names=['ix','R','sg','P','geo','nu','g','tid']; np.savez(out+'.tmp.npz',rec=rec,inf=inf,mc=np.array(mc),mp=np.concatenate(mp),gi=np.concatenate(gi),gh=np.concatenate(gh),gp=np.concatenate(gp),gm=np.concatenate(gm_),**{k:np.concatenate(A[a]) for a,k in enumerate(names)})
    os.rename(out+'.tmp.npz',out); print('joint',b,'done',n,round(time.time()-t0),flush=True)
if __name__=='__main__':
    os.makedirs(OUT,exist_ok=True); k,nw=int(sys.argv[1]),int(sys.argv[2]); TT=setup()
    while True:
        for b in range(20):
            if b%nw==k: main(b,TT)
        if all(os.path.exists(f'{OUT}b{b:02d}.npz') for b in range(20) if b%nw==k): break
        time.sleep(60)
# cache stamp 2 (numba caches inlined core3 functions: change this line whenever core3.py changes)
