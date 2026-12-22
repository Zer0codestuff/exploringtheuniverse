"""Independent check of a Gaia anomaly with ground-based astrometry (MPC): joint fits of ballistic, constant-force and impulse models.
ground.py NUM [NUM...]"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from pass2 import *
import kick,mpc,warnings
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.auto_max_age=None; warnings.filterwarnings('ignore')
T0L,T1L=-5480.,6200.
OBSC={}
for l in open('data/solarsystem/cat/ObsCodes.html'):
    try: OBSC[l[:3]]=(np.radians(float(l[4:13])),float(l[13:21]),float(l[21:30]))
    except ValueError: pass
SIG={'F51':.08,'F52':.08,'W84':.06,'I41':.1,'T05':.14,'T08':.14,'M22':.14,'W68':.14,'G96':.18,'V06':.2,'703':.45,'645':.12,'691':.25,'704':.6,'568':.12,'309':.12,'G45':.3,'644':.35,'699':.6,'608':.4,'E12':.45,'D29':.4,'C51':9}
def parse(num):
    d=mpc.get(num); L=[l for s in d.obs80 for l in str(s).split('\n')]; t=[];ra=[];de=[];st=[];mg=[]
    for l in L:
        if len(l)<80 or l[14] in 'SsRrVvXxB' : continue
        c=l[77:80]
        if c not in OBSC or OBSC[c][1]==0: continue
        try:
            y,m,day=l[15:19],l[20:22],float(l[23:32]); jd=Time(f'{y}-{m}-{int(day):02d}',scale='utc').jd1+Time(f'{y}-{m}-{int(day):02d}',scale='utc').jd2+day%1
            r=(float(l[32:34])+float(l[35:37])/60+float(l[38:44])/3600)*15; q=(float(l[45:47])+float(l[48:50])/60+float(l[51:56])/3600)*(-1 if l[44]=='-' else 1)
        except ValueError: continue
        t.append(jd-E.JD0); ra.append(np.radians(r)); de.append(np.radians(q)); st.append(c)
    t=np.array(t); k=(t>T0L+60)&(t<T1L-20); return t[k],np.array(ra)[k],np.array(de)[k],np.array(st)[k]
def ltab():
    h=8.; T=Tab.__new__(Tab); fn='data/solarsystem/eph/tab_long.npz'
    if not os.path.exists(fn): os.rename('data/solarsystem/eph/tab_de440_h8.0.npz','data/solarsystem/eph/keep8.npz'); d=E.table(8.,T0L,T1L); os.rename('data/solarsystem/eph/tab_de440_h8.0.npz',fn); os.rename('data/solarsystem/eph/keep8.npz','data/solarsystem/eph/tab_de440_h8.0.npz')
    d=np.load(fn); T.h=8.;T.t0=float(d['t0']);T.n=int(d['n']); T.sun,T.pl,T.ast,T.gma,T.ids=[np.ascontiguousarray(d[k]) for k in ('sun','pl','ast','gma','ids')]
    T.eph=E.Eph(ast=False); T.vsun=T.eph.sunearth(np.array([2670.]))[1][:,0].copy(); n=T.n;S=K.S
    T.X0=np.zeros((n,3));T.V0=np.zeros((n,3));T.F=np.zeros((n,S,3));T.Y0=np.zeros((n,3,9));T.W0=np.zeros((n,3,9));T.FY=np.zeros((n,S,3,9)); return T
def ground(TL,x,v,tg,num,obs):
    """residuals (arcsec) and partials of ground observations at the given orbit"""
    t,ra,de,st=obs; k0=int(round((tg-TL.t0)/TL.h)); sk=np.flatnonzero(TL.ids-2000000==num); sk=int(sk[0]) if len(sk) else -1
    K.integrate(x,v,k0,0,TL.n,TL.h,TL.sun,TL.vsun,TL.pl,E.GMPL,TL.ast,TL.gma,sk,np.zeros(3),0.,True,TL.X0,TL.V0,TL.F,TL.Y0,TL.W0,TL.FY)
    tt=Time(E.JD0,t,format='jd',scale='utc'); tcb=(tt.tcb.jd1-E.JD0)+tt.tcb.jd2; sun,_,ear,_=TL.eph.sunearth(tcb)
    g=tt.sidereal_time('apparent','greenwich').rad; import erfa; pn=erfa.pnm06a(tt.tt.jd1,tt.tt.jd2)
    lo=np.array([OBSC[c][0] for c in st]);rc=np.array([OBSC[c][1] for c in st]);rs=np.array([OBSC[c][2] for c in st]); q=np.array([rc*np.cos(g+lo),rc*np.sin(g+lo),rs])*6378.137/E.AU
    xo=ear+np.einsum('nji,jn->in',pn,q); R=np.zeros((len(t),2)); P=np.zeros((len(t),2,9)); p=np.zeros(3); Y=np.zeros((3,9))
    for i in range(len(t)):
        tau=.01
        for _ in range(3): k,th,hh=K.dense(tcb[i]-tau,TL.t0,TL.h,k0,TL.X0,TL.V0,TL.F,p); d=p-xo[:,i]; D=np.sqrt(d@d); tau=D/E.C_AUD
        K.densey(k,th,hh,TL.Y0,TL.W0,TL.FY,Y); u=d/D; ca,sa,cd,sd=np.cos(ra[i]),np.sin(ra[i]),np.cos(de[i]),np.sin(de[i]); e=np.array([-sa,ca,0]); n=np.array([-sd*ca,-sd*sa,cd]); o=np.array([cd*ca,cd*sa,sd])
        R[i]=(o-u)@e*206264.806,(o-u)@n*206264.806; P[i,0]=e@Y/D*206264.806; P[i,1]=n@Y/D*206264.806
    return R,P
def analyse(num,T,T1,L,ref,TL,verbose=True,gsc=1.):
    for f in sorted(glob.glob('data/solarsystem/fit/b??.npz')):
        rec=np.load(f)['rec']; w=rec[rec[:,1]==num]
        if len(w): break
    b=int(f[-6:-4]); r=w[0]; q=next(iter(objects(b,ids=[int(r[0])])))[2]; o=mk(T.eph,q); R,sg,P,geo,nu,cols,hh,ne=second(o,r[10:13].copy(),r[13:16].copy(),r[9],num,T,T1,L)
    g=nu>0; Rk=1329/np.sqrt(.15)*10**(-.2*r[6])/2; t=geo[g,0]; ms=np.array([ref[c[0]][1]/ref[c[0]][0] for c in cols]); z,A=kick.design(R[g],sg[g],P[g],.4*Rk,.4*Rk,P[g][:,9:-1] if len(cols) else None,ms if len(cols) else None)
    n=g.sum(); sv=T.eph.sunearth(np.array([r[9]])); xh=r[10:13]-sv[0][:,0]; vh=r[13:16]-sv[1][:,0]
    obs=parse(num); GR,GP=ground(TL,r[10:13].copy(),r[13:16].copy(),r[9],num,obs); tG,_,_,st=obs
    # nightly means per station; systematic floor per night
    key=np.array([f'{c}{int(a+.3)}' for c,a in zip(st,tG)]); uk,inv=np.unique(key,return_inverse=True); ng=len(uk); s1=np.array([SIG.get(c,.5) for c in st]); 
    ok=np.abs(GR).max(1)<np.maximum(3.,8*s1); W=np.bincount(inv,ok/s1**2,ng); keep=W>0; mean=lambda y:np.bincount(inv,y*ok/s1**2,ng)[keep]/W[keep]
    tn=mean(tG); sn=np.sqrt(1/W[keep]+(.35*np.bincount(inv,s1,ng)[keep]/np.bincount(inv,minlength=ng)[keep])**2)*gsc; Rn=np.c_[mean(GR[:,0]),mean(GR[:,1])]; Pn=np.array([[mean(GP[:,c,j]) for j in range(9)] for c in range(2)])  # (2,9,ng)
    S=np.r_[np.full(3,1e-7),np.full(3,1e-9)]; nb_=A.shape[1]
    zg=np.r_[Rn[:,0]/sn,Rn[:,1]/sn]; Ag=np.zeros((2*len(tn),nb_)); Ag[:,:6]=np.r_[(Pn[0][:6].T*S)/sn[:,None],(Pn[1][:6].T*S)/sn[:,None]]
    def solve(zz,AA): 
        d=np.sqrt((AA**2).sum(0)); d[d==0]=1; c,*_=np.linalg.lstsq(AA/d,zz,rcond=1e-15); C=np.linalg.pinv((AA/d).T@(AA/d)); return c/d,((zz-AA/d@c)**2).sum(),np.sqrt(np.diag(C))/d
    # robustify ground data with the most flexible model
    def extra(tk,kind):
        eg=np.zeros((len(z),3)); em=np.zeros((2*len(tn),3))
        if kind=='A':
            eg[:n]=P[g][:,6:9]*1e-13/sg[g][:,None]; em=np.r_[Pn[0][6:9].T*1e-13/sn[:,None],Pn[1][6:9].T*1e-13/sn[:,None]]
        else:
            D=kick.kickmat(xh,vh,tk-r[9]); a=t>tk; eg[:n][a]=(P[g][:,:6]@D/sg[g][:,None])[a]; a=tn>tk
            em=np.r_[(Pn[0][:6].T@D/sn[:,None])*a[:,None],(Pn[1][:6].T@D/sn[:,None])*a[:,None]]
        return eg,em
    res={}; s2G=None
    eA=extra(0,'A'); X=np.r_[np.c_[A,eA[0][:,1:2]],np.c_[Ag,eA[1][:,1:2]]]
    good=np.ones(2*len(tn),bool)
    c0,h0,_=solve(z,A); c,h,_=solve(z,A); Dof=n-7
    # gaia-only kick
    c0g,out=kick.scan(t,z,A,P[g][:,:6]/sg[g][:,None],xh,vh,r[9],1.,0,xh); best=out[np.argmax(out[:,1])]
    sG=max(1,(h0-best[1])/(Dof-2))
    for it in range(4):
        tot={}
        for lab,cols_ in (('ballistic',None),('A2',eA)):
            a=A/np.sqrt(sG); y=z/np.sqrt(sG); B=Ag; 
            if cols_ is not None: a=np.c_[a,cols_[0][:,1:2]/np.sqrt(sG)]; B=np.c_[B,cols_[1][:,1:2]]
            c,h,e=solve(np.r_[y,zg[good]],np.r_[a,B[good]]); rg=zg-B@c; tot[lab]=(h,c[-1],e[-1],((y-a@c)**2).sum(),(rg[good]**2).sum(),rg)
        kb=None
        for o_ in out:
            ek=extra(o_[0],'K'); a=np.c_[A,ek[0][:,1:2]]/np.sqrt(sG); B=np.c_[Ag,ek[1][:,1:2]]; c,h,e=solve(np.r_[z/np.sqrt(sG),zg[good]],np.r_[a,B[good]])
            if kb is None or h<kb[0]: rg=zg-B@c; kb=(h,c[-1],e[-1],((z/np.sqrt(sG)-a@c)**2).sum(),(rg[good]**2).sum(),rg,o_[0])
        tot['kick']=kb; bm=min(tot,key=lambda k:tot[k][0]); q=np.abs(tot[bm][5]); m=1.48*np.median(q); g2=q<4*max(m,.5)
        if (g2==good).all(): break
        good=g2
    if verbose:
        print(f"== {num} H={r[6]:.1f} a={r[4]:.3f} Gaia n={n} chi2/dof={h0/Dof:.2f}; ground nights={len(tn)} {tn.min()/365.25+2010:.1f} to {tn.max()/365.25+2010:.1f}, used {good.sum()}/{len(good)} coordinates; Gaia scale {sG:.2f}")
        print(f"   Gaia-only best T kick: t={best[0]:.0f} dv={best[8]:.1f}+-{best[7]*np.sqrt(sG):.1f} um/s dchi2/s2={best[1]/sG:.1f}")
        for k_,v_ in tot.items(): print(f"   {k_:9s} chi2={v_[0]:.1f} (Gaia {v_[3]:.1f}, ground {v_[4]:.1f})"+('' if k_=='ballistic' else f" value={v_[1]:.3f}+-{v_[2]:.3f} "+('um/s at %.0f'%v_[6] if k_=='kick' else 'e-13 au/d2')))
    return num,tot,best,sG,tn,sn,Rn,good
if __name__=='__main__':
    T=Tab(8.);T1=Tab(1.);L=Lib(T); ref=update_gm(T,T1,L); TL=ltab(); TL.gma[:]=T.gma
    for a in sys.argv[1:]:
        try: analyse(int(a),T,T1,L,ref,TL)
        except Exception as e: import traceback; traceback.print_exc()
