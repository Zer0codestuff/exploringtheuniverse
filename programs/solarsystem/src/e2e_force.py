"""End-to-end injection for the census of hidden comets: every planted asteroid goes through the WHOLE chain a real one went through, no shortcut:
Gaia-only orbit -> ground residuals (gate: median <= 3 arcsec) -> else the repair loop of repair.py (gate: median < 1 arcsec, without any force) -> robust joint fit with its own outliers and noise -> A2 / its own error / K -> quality cuts -> threshold 6.5.
e2e_force.py K NW [N per bin] -> data/solarsystem/hc/e2e_K.csv. Forces: 238P and 358P (JPL), same active fraction (1/D) and same gas (1/D^3), at the distance law of water (limits2.weight)."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,time,jlib as J,limits2 as L,census as C
from repair import offs
KA=1.0634; REACH=(150,700,2000,5000,1e5,1e5,1e5,1e5,1e5)
def move(d,dY):
    e=dict(d); e['R']=d['R']-d['P'][:,:6]@dY; h=d['h'].copy(); h[:,4]-=d['gP'][:,0,:6]@dY; h[:,5]-=d['gP'][:,1,:6]@dY; e['h']=h; return e
def med(d): return np.median(np.abs(d['h'][:,4:6]).max(1))
S=np.r_[np.full(3,1e-7),np.full(3,1e-9)]
def gaiafit(d):
    k=(d['nu']>0)&(d['sg']<1e3); A=d['P'][k][:,:6]*S; w=1/d['sg'][k]; y=d['R'][k].copy(); g=np.ones(len(y),bool); c=np.zeros(6)
    for _ in range(4):
        a=A[g]*w[g][:,None]; n=np.sqrt((a**2).sum(0)); c=np.linalg.lstsq(a/n,y[g]*w[g],rcond=1e-12)[0]/n; r=(y-A@c)*w; s=max(1,1.4826*np.median(np.abs(r[g]))); g2=np.abs(r)<6*s
        if (g2==g).all(): break
        g=g2 if g2.sum()>8 else g
    return c*S
def repair(d):
    for it in range(9):
        m=med(d)
        if m<1. and it: return d,True,m
        dt=np.abs(d['h'][:,0]-np.clip(d['h'][:,0],d['geo'][0,0],d['geo'][-1,0])); kk=dt<REACH[it]
        if kk.sum()<3: kk=dt<=np.sort(dt)[min(len(dt)-1,5)]
        dd=dict(d); dd['mc']=np.zeros((0,5)); dd['M']=np.zeros((len(d['R']),0)); dd['gM']=np.zeros((len(d['h']),2,0)); p=J.Prob(dd,gkeep=kk); s0=p.sig.copy(); y=p.y.copy(); nG,ng=p.nG,p.ngp
        for z in range(12):
            zz=np.abs(y)/np.sqrt(s0**2+p.b**2); zg=np.maximum(zz[nG:nG+ng],zz[nG+ng:]); cg=3*max(1.,np.median(zg)); cG=3*max(1.,1.48*np.median(zz[:nG])); p.sig=s0*np.sqrt(np.r_[1+(zz[:nG]/cG)**2,np.tile(1+(zg/cg)**2,2)]); c,*_=p.solve(); y=p.raw(c)
        d=move(d,c[:6]*S)
    return d,False,med(d)
def plant(d,A):
    e=dict(d); e['R']=d['R']+d['P'][:,7]*1e-13*A; h=d['h'].copy(); h[:,4]+=d['gP'][:,0,7]*1e-13*A; h[:,5]+=d['gP'][:,1,7]*1e-13*A; e['h']=h; return e
def fitA(d,gate=None):
    """second stage: the force is in the model BEFORE outliers are cut and noise is scaled. gate: days around Gaia used first (repair loop with force)"""
    A=0.; e=d
    for it in range(5):
        p=J.Prob(e); ex=p.Ang[:,1:2]; s0=p.sig.copy(); y=p.y.copy(); nG,ng=p.nG,p.ngp
        for z in range(12):
            zz=np.abs(y)/np.sqrt(s0**2+p.b**2); zg=np.maximum(zz[nG:nG+ng],zz[nG+ng:]); cg=3*max(1.,np.median(zg)); cG=3*max(1.,1.48*np.median(zz[:nG])); p.sig=s0*np.sqrt(np.r_[1+(zz[:nG]/cG)**2,np.tile(1+(zg/cg)**2,2)]); c,*_=p.solve(ex); y=p.raw(c,ex)
        A+=c[-1]; e=move(plant(e,-c[-1]),c[:6]*S)
        if abs(c[-1])<1e-3*abs(A)+1e-3: break
    p=J.fit(e); c,er,_,_=p.solve(p.Ang[:,1:2]); q=er[-1]; A+=c[-1]; e=plant(e,-c[-1]); p=J.fit(e); c,er,_,_=p.solve(p.Ang[:,1:2]); A+=c[-1]
    return dict(z2=A/er[-1]/KA,A2f=A,eA2f=er[-1],f2=p.f,drop2=p.ngdrop/(p.ngdrop+p.ngp),nG2=p.nG,ngp2=p.ngp,med2=med(move(e,c[:6]*S)),good2=bool((p.nG>=12)&(p.ngp>=25)&(p.ngdrop<.2*(p.ngdrop+p.ngp))&(p.f<3)))
def chain(d,A):
    """returns path, A2/error/K, share, quality flag, median ground miss"""
    e=plant(d,A); e=move(e,gaiafit(e)); m0=med(e); path='direct'
    if not m0<=3:
        path='repair'; e,ok,m=repair(e)
        if not ok: return dict(path='no convergence',m0=m0,m1=m,**fitA(e))
    p=J.fit(e); c,er,_,_=p.solve(p.Ang[:,1:2]); good=(p.nG>=12)&(p.ngp>=25)&(p.ngdrop<.2*(p.ngdrop+p.ngp))&(p.f<3); return dict(**(fitA(e) if not good else {}),path=path,m0=m0,z=c[-1]/er[-1]/KA,Af=c[-1],eAf=er[-1],good=bool(good),f=p.f,drop=p.ngdrop/(p.ngdrop+p.ngp),nG=p.nG)
if __name__=='__main__':
    k,nw,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 150; c=L.sample(); wt=L.weight(L.g,c.a.values,c.e.values)/L.weight(lambda r:r**-2.,c.a.values,c.e.values); c['w']=wt; rng=np.random.default_rng(77+k); R=[]; T=time.time()
    for b in range(k,20,nw):
        J.JD='data/solarsystem/joint/'; B=J.Bin(b); num=B.rec[:,1].astype(int); q=c[(c.bin==b)&(c.rep==0)]; q=q[q.index.isin(num)]; pos={n:i for i,n in enumerate(num)}
        for n in rng.permutation(q.index.values)[:N]:
            r=q.loc[n]; d=B.get(pos[n]); s=rng.choice([-1,1])
            for lab,A in [('none',0.)]+[(f'{nm} {l}',s*A0*r.w*(D0/r.D_)**p) for nm,A0,D0 in (('238P',1000.,.8),('358P',2300.,.64)) for l,p in (('fraction',1),('gas',3))]:
                try: o=chain(d,A)
                except Exception as x: o=dict(path='error '+repr(x)[:40])
                R.append(dict(num=n,a=r.a,D=r.D_,sA2=r.sA2,lab=lab,A=A,z0=abs(A)/r.sA2,**o))
        pd.DataFrame(R).to_csv(f'data/solarsystem/hc/e3e_{k}.csv',index=False,float_format='%.5g'); print(b,len(R),round(time.time()-T),flush=True); del B
