"""Faster wide net (same test as unk_wide.py): tracklets are first compared with the grid of allowed orbits in place and motion together (tree, one per day), only the survivors get the exact two-number fit.
unk_wide2.py W SHIFT all|ID.. -> wide_SHIFT_ID.json"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,time,unk_link as L,unk_orb as U,unk_ztftrk as T,unk_wide as WD; from scipy.interpolate import RectBivariateSpline as RB; from scipy.spatial import cKDTree; from scipy.ndimage import binary_dilation; D=L.D; Q=L.Q; AS=L.AS
def cands(sid,W,sh,TB):
    g,d,r,v,c,te=T.family(sid); tb=float(L.E.tcb2tdb(np.array([te]))[0]); Y=d[[f'y{k}' for k in range(6)]].values.reshape(*c.shape,6); good=((c-c.min()<37)&((d.e<1)&(d.q>.1)).values.reshape(c.shape)); G=g.g_mag.mean(); G=20.45 if not np.isfinite(G) else G; thin=good.sum()<400; good=binary_dilation(good,np.ones((3,3)),iterations=2)&np.isfinite(Y).all(2)&(d.e<1.3).values.reshape(c.shape); ii,jj=np.where(good); Yg=Y[good]; cs=RB(np.arange(len(r)),np.arange(len(v)),np.minimum(c-c.min(),300),kx=1,ky=1); rm=max(r[ii].min(),.03)
    x=TB[(TB.t0>tb-W)&(TB.t0<tb+W)&(TB.st!='258')&(np.abs(TB.t0-tb)>.3)]; out=[]; u0=L.uv(x.ra0.values,x.dec0.values); u1=L.uv(x.ra1.values,x.dec1.values); t0=x.t0.values; dt=x.t1.values-t0; mo=(u1-u0)/dt[:,None]; day=np.floor(t0).astype(int); npre=0
    def nb(F):
        H=np.full(c.shape+(3,),np.nan); H[good]=F; z=np.full(c.shape,0.)
        for ax in (0,1):
            q=np.linalg.norm(np.diff(H,axis=ax),axis=2); q=np.nan_to_num(q); s=[slice(None)]*2; s2=[slice(None)]*2; s[ax]=slice(1,None); s2[ax]=slice(None,-1); z[tuple(s)]=np.maximum(z[tuple(s)],q); z[tuple(s2)]=np.maximum(z[tuple(s2)],q)
        return z[good]
    for dd in np.unique(day):
        k=np.flatnonzero(day==dd); o=np.array([Q.planets(dd+z)[3]-Q.planets(dd+z)[0] for z in (0.,1.)]); p=U.pred(Yg,np.array([dd,dd+1.]),tb,o); m=p[:,1]-p[:,0]; q=(p[:,0]+p[:,1])/2; ds,dm=nb(q),nb(m); ds,dm=np.maximum(ds,np.median(ds)),np.maximum(dm,np.median(dm)); sd,sm=np.median(ds)+1e-7,np.median(dm)+1e-7
        ut=u0[k]+mo[k]*(dd+.5-t0[k])[:,None]; tr=cKDTree(np.c_[q/sd,m/sm]); K=min(4,len(q)); _,h=tr.query(np.c_[ut/sd,mo[k]/sm],k=K); h=h.reshape(len(k),K)
        tol=(1.8/AS+.03*np.linalg.norm(u1[k]-u0[k],axis=1))/dt[k]+60/AS/rm
        ok=(np.linalg.norm(q[h]-ut[:,None],axis=2)<1.6*ds[h]+60/AS+.5*tol[:,None])&(np.linalg.norm(m[h]-mo[k][:,None],axis=2)<1.6*dm[h]+tol[:,None])
        for a in np.flatnonzero(ok.any(1)):
            npre+=1; n=k[a]; e=h[a][ok[a].argmax()]; s=np.array([ii[e],jj[e]],float); z=x.iloc[n]; tt=np.array([z.t0,z.t1]); ob=np.array([Q.planets(w)[3]-Q.planets(w)[0] for w in tt])+Q.topo([z.st]*2,tt); A,B=np.radians(z.ra0),np.radians(z.dec0); E1=np.array([-np.sin(A),np.cos(A),0]); E2=np.array([-np.sin(B)*np.cos(A),-np.sin(B)*np.sin(A),np.cos(B)]); M=np.array([E1,E2])
            def orb(s):
                s=np.clip(s,0,[len(r)-1.001,len(v)-1.001]); i,j=int(s[0]),int(s[1]); f,w=s-[i,j]; return (1-f)*(1-w)*Y[i,j]+f*(1-w)*Y[i+1,j]+(1-f)*w*Y[i,j+1]+f*w*Y[i+1,j+1]
            f=lambda S:U.pred(np.array([orb(s) for s in S]),tt,tb,ob)
            s0=s.copy(); bad=False
            for it in range(6):
                P=f([s,s+[.3,0],s+[0,.3],s-[.3,0],s-[0,.3]]); X=(P[:,0]-u0[n])@M.T; J=np.array([X[1]-X[3],X[2]-X[4]]).T/.6
                st=-np.linalg.solve(J.T@J+(.3/AS)**2*np.eye(2),J.T@X[0]); sn=np.linalg.norm(st); s=np.clip(s+st*min(1,4./max(sn,1e-9)),0,[len(r)-1.001,len(v)-1.001])
                if sn<.01: break
            if bad: continue
            P=f([s]); res=(P[0,0]-u0[n])@M.T; dmv=((P[0,1]-P[0,0])-(u1[n]-u0[n]))@M.T; mv=np.linalg.norm(u1[n]-u0[n])*AS; dq=np.linalg.norm(dmv)*AS; chi=float(cs(s[0],s[1])[0,0])
            if np.linalg.norm(res)*AS>5 or dq>1.8+.03*mv or (chi>25 and not thin): continue
            out.append((int(z.tid),z.trk,z.st,z.t0-tb,z.mag,dq,chi,orb(s)))
    cands.pre=npre; return out,tb,G
WD.cands=cands
if __name__=='__main__':
    W,sh=float(sys.argv[1]),float(sys.argv[2]); TB=L.table(sh)
    if sys.argv[3]=='all': cl=pd.read_csv(D+'class.csv').sort_values('NEO',ascending=False); ids=[x for x in cl.source_id[~cl.known] if x not in (-4162401559,-4163320937)]
    elif sys.argv[3]=='rest': cl=pd.read_csv(D+'class.csv').sort_values('MC'); u={int(v) for l in open(D+'objects.txt') for v in l.split()[1].split('+')[0].split(',')}|{-4161390590}; ids=[x for x in cl.source_id[~cl.known] if x not in u and x not in cl.source_id[cl.NEO>.5].values]
    else: ids=[int(x) for x in sys.argv[3:]]
    for x in ids:
        t=time.time()
        try: WD.run(x,W,sh,TB)
        except Exception as e: print(x,'fail',repr(e)[:120],flush=True)
        print('   prefilter',getattr(cands,'pre',0),'total %.0f s'%(time.time()-t),flush=True)
    print('done')
