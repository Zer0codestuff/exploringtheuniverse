"""Asteroids that repair.py could not join with their ground data (they never reached the census): same loop, but with the sideways force A2 free from the second step on. A strong hidden comet must show up here.
noconv_force.py -> data/solarsystem/hc/noconv.csv"""
import sys,re,glob; sys.path[:0]=['programs/solarsystem/src','.']
import time,joint as Jn,jlib as J,pandas as pd; from joint import *
S=np.r_[np.full(3,1e-7),np.full(3,1e-9)]; REACH=(150,700,2000,5000,1e5,1e5,1e5,1e5,1e5,1e5,1e5,1e5)
def run(o,rec,TT,free):
    T,T2,L,ref,G=TT; num=int(rec[1]); d=G.get(num); x,v=rec[10:13].copy(),rec[13:16].copy(); ng=np.zeros(3); out=dict(num=num,a=rec[4],H=rec[6],nt=o.nt,nobs=0 if d is None else len(d),free=free,med=np.nan)
    for it in range(12):
        w=joint(o,x,v,rec[9],num,T,T2,L,G,d,ng=ng)
        if w is None: out['why']='integration'; return out
        R,sg,P,geo,nu,cols,hh,ne,gr=w
        if gr is None or len(gr[0])<3: out['why']='no ground data'; return out
        h,gP=gr; e=np.abs(h[:,4:6]).max(1); out.update(med=np.median(e),ngp=len(h),far=(e>30).mean(),it=it)
        dd=dict(rec=rec,num=num,H=rec[6],R=R,sg=sg,P=np.c_[P[:,:9],P[:,-1]],geo=geo,nu=nu,mc=np.zeros((0,5)),h=h,gP=gP[:,:,:9],M=np.zeros((o.nt,0)),gM=np.zeros((len(h),2,0)))
        if out['med']<1. and it>4 or it==11:
            p=J.fit(dd); c,er,_,_=p.solve(p.Ang[:,1:2]); out.update(A2=ng[1]*1e13+c[-1],eA2=er[-1],f=p.f,drop=p.ngdrop/(p.ngdrop+p.ngp),nG=p.nG); return out
        dt=np.abs(h[:,0]-np.clip(h[:,0],geo[0,0],geo[-1,0])); kk=dt<REACH[it]
        if kk.sum()<3: kk=dt<=np.sort(dt)[min(len(dt)-1,5)]
        p=J.Prob(dd,gkeep=kk); ex=p.Ang[:,1:2] if free and it>1 else None; s0=p.sig.copy(); y=p.y.copy(); nG,n=p.nG,p.ngp
        for z in range(12): zz=np.abs(y)/np.sqrt(s0**2+p.b**2); zg=np.maximum(zz[nG:nG+n],zz[nG+n:]); cg=3*max(1.,np.median(zg)); cG=3*max(1.,1.48*np.median(zz[:nG])); p.sig=s0*np.sqrt(np.r_[1+(zz[:nG]/cG)**2,np.tile(1+(zg/cg)**2,2)]); c,*_=p.solve(ex); y=p.raw(c,ex)
        x=x+c[:3]*S[:3]; v=v+c[3:6]*S[3:]
        if ex is not None: ng=ng+np.array([0,c[-1]*1e-13,0])
    return out
if __name__=='__main__':
    import json; ST={int(k):np.array(v) for k,v in json.load(open('data/solarsystem/hc/noconv_start.json')).items()}; TT=setup(); R=[]; T0=time.time()   # start: orbit of the MPC file (hc6.py), the Gaia-only orbit was the reason why the loop failed
    for b in range(20):
        rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; pos={int(rec[i,0]):i for i in np.flatnonzero(np.isin(rec[:,1].astype(int),list(ST))&(rec[:,3]>0))}
        for s,mm,qq in objects(b,ids=list(pos)):
            r=rec[pos[int(s)]].copy(); r[10:16]=ST[int(r[1])]
            for fr in (0,1):
                o=mk(TT[0].eph,qq)
                try: R.append(run(o,r,TT,fr))
                except Exception as x: R.append(dict(num=int(r[1]),free=fr,why=repr(x)[:60]))
                if R[-1].get('med',9)<1: break
        pd.DataFrame(R).to_csv('data/solarsystem/hc/noconv.csv',index=False,float_format='%.5g'); print(b,len(R),round(time.time()-T0),flush=True)
    d=pd.DataFrame(R); d['z']=d.A2/d.eA2/1.0634; print(d.round(3).to_string())
