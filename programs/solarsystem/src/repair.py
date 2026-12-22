"""Objects whose Gaia-only orbit misses the ground data by more than 3 arcsec (short Gaia arcs, near-Earth asteroids): iterate the joint fit with
new integrations, then store them in the same format as joint/. repair.py k nw -> data/solarsystem/rep/bXX.npz"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import joint as Jn, jlib as J, numpy as np, os, time
from joint import *
def offs(B): return np.array([np.median(np.abs(B.gh[B.ga[i]:B.ga[i+1],4:6]).max(1)) if B.ga[i+1]>B.ga[i]+5 else np.nan for i in range(len(B.rec))])
def main(b,TT,lim=3.,only=None,dst='data/solarsystem/rep'):
    out=f'{dst}/b{b:02d}.npz'
    if os.path.exists(out) or (only is None and not os.path.exists(f'data/solarsystem/joint/b{b:02d}.npz')): return
    T,T2,L,ref,G=TT
    if only is None: B=J.Bin(b); m=offs(B); rec=B.rec.copy(); sel=np.flatnonzero(m>lim); del B
    else:
        rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; sel=np.flatnonzero(np.isin(rec[:,1],only)&(rec[:,3]>0))
        if not len(sel): return
    pos={int(rec[i,0]):i for i in sel}
    A=[[] for _ in range(8)]; mc=[]; mp=[]; gi=[];gh=[];gp=[];gm_=[]; inf=np.zeros((len(rec),3)); t0=time.time(); n=0; keep=np.zeros(len(rec),bool)
    for s,mm,q in objects(b,ids=list(pos)):
        i=pos[int(s)]; r=rec[i]; num=int(r[1]); o=mk(T.eph,q); x,v=r[10:13].copy(),r[13:16].copy(); d=G.get(num); w=None; ok=False
        try:
            for it in range(9):
                w=joint(o,x,v,r[9],num,T,T2,L,G,d)
                if w is None: break
                R,sg,P,geo,nu,cols,hh,ne,gr=w
                if gr is None or len(gr[0])<3: break
                h,gP=gr; med=np.median(np.abs(h[:,4:6]).max(1)); 
                if med<1. and it: ok=True; break
                dd=dict(rec=r,num=num,H=r[6],R=R,sg=sg,P=np.c_[P[:,:9],P[:,-1]],geo=geo,nu=nu,mc=np.zeros((0,5)),h=h,gP=gP[:,:,:9],M=np.zeros((o.nt,0)),gM=np.zeros((len(h),2,0)))
                # sequential use of the ground data: only epochs the present orbit can reach within about 100 arcsec (linear regime), Gaia window first
                e=np.abs(h[:,4:6]).max(1); dt=np.abs(h[:,0]-np.clip(h[:,0],geo[0,0],geo[-1,0])); reach=(150,700,2000,5000,1e5,1e5,1e5,1e5,1e5)[it]; kk=dt<reach
                if kk.sum()<3: kk=dt<=np.sort(dt)[min(len(dt)-1,5)]
                p=J.Prob(dd,gkeep=kk); s0=p.sig.copy(); y=p.y.copy(); nG,ng=p.nG,p.ngp
                for z in range(12):
                    zz=np.abs(y)/np.sqrt(s0**2+p.b**2); zg=np.maximum(zz[nG:nG+ng],zz[nG+ng:]); cg=3*max(1.,np.median(zg)); cG=3*max(1.,1.48*np.median(zz[:nG])); p.sig=s0*np.sqrt(np.r_[1+(zz[:nG]/cG)**2,np.tile(1+(zg/cg)**2,2)]); c,*_=p.solve(); y=p.raw(c)
                x=x+c[:3]*1e-7; v=v+c[3:6]*1e-9
        except Exception as ex: print('fail',num,repr(ex)[:80],flush=True); continue
        if w is None or not ok: print('no convergence',num,'a %.2f H %.1f nt %d'%(r[4],r[6],o.nt),flush=True); continue
        n+=1; rec[i,10:13]=x; rec[i,13:16]=v; inf[i]=hh,ne,len(gr[0]); gm=np.array([o.g[o.ts[a]] for a in range(o.nt)])
        for a,xx in enumerate((np.full(o.nt,i,np.int32),R,sg.astype('f4'),np.c_[P[:,:9],P[:,-1]].astype('f4'),geo,nu.astype('i1'),gm.astype('f4'),o.tid)): A[a].append(xx)
        for a,c in enumerate(cols): mc.append((i,)+c); mp.append(P[:,9+a].astype('f4'))
        if gr is None: continue
        gi.append(np.full(len(gr[0]),i,np.int32)); gh.append(gr[0]); gp.append(gr[1][:,:,:9].astype('f4'))
        for a in range(len(cols)): gm_.append(gr[1][:,:,9+a].astype('f4'))
    if not n: return
    names=['ix','R','sg','P','geo','nu','g','tid']; os.makedirs(dst,exist_ok=True); np.savez(out+'.tmp.npz',rec=rec,inf=inf,mc=np.array(mc).reshape(-1,6),mp=np.concatenate(mp) if mp else np.zeros(0,"f4"),gi=np.concatenate(gi),gh=np.concatenate(gh),gp=np.concatenate(gp),gm=np.concatenate(gm_) if gm_ else np.zeros((0,2),"f4"),**{k:np.concatenate(A[a]) for a,k in enumerate(names)})
    os.rename(out+'.tmp.npz',out); print('repair',b,'done',n,'of',len(sel),round(time.time()-t0),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='only':   # repair.py only DST num num ...
        TT=setup()
        for b in range(20): main(b,TT,only=[int(a) for a in sys.argv[3:]],dst=sys.argv[2])
    else:
        k,nw=int(sys.argv[1]),int(sys.argv[2]); TT=setup()
        for b in range(20):
            if b%nw==k: main(b,TT)
