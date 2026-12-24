"""Wide net in the isolated tracklet file: every tracklet within W days whose place AND motion fit one orbit allowed by the Gaia track (two free numbers, four measured) gives a joint orbit; it counts only if that orbit then finds at least two more tracklets (unk_link.grow, chance of single additions small because the ellipse is small).
unk_wide.py W SHIFT ID.. | W SHIFT all PART NPART. SHIFT in days moves the tracklet file (null). -> wide_SHIFT_ID.json. Controls: the linked objects."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,copy,os,time,unk_link as L,unk_orb as U,unk_ztftrk as T,unk_ztf as Z; from scipy.interpolate import RectBivariateSpline as RB; D=L.D; Q=L.Q; AS=L.AS
def cands(sid,W,sh,TB):
    g,d,r,v,c,te=T.family(sid); tb=float(L.E.tcb2tdb(np.array([te]))[0]); Y=d[[f'y{k}' for k in range(6)]].values; good=((c-c.min()<37)&((d.e<1)&(d.q>.1)).values.reshape(c.shape)); G=g.g_mag.mean(); G=20.45 if not np.isfinite(G) else G; Yg=Y[good.ravel()]; lr=np.log(r); cs=RB(lr,v,np.minimum(c-c.min(),300),kx=1,ky=1)
    x=TB[(TB.t0>tb-W)&(TB.t0<tb+W)&(TB.st!='258')&(np.abs(TB.t0-tb)>.3)]; out=[]; u0=L.uv(x.ra0.values,x.dec0.values); day=np.floor(x.t0.values).astype(int)
    for dd in np.unique(day):
        k=np.flatnonzero(day==dd); o=(Q.planets(dd+.5)[3]-Q.planets(dd+.5)[0])[None]; p=U.pred(Yg,np.array([dd+.5]),tb,o)[:,0]; cen=p.mean(0); cen/=np.linalg.norm(cen); R=np.linalg.norm(p-cen,axis=1).max(); near=k[np.linalg.norm(u0[k]-cen,axis=1)<R+.03]
        for h in near:
            q=x.iloc[h]; tt=np.array([q.t0,q.t1]); ob=np.array([Q.planets(z)[3]-Q.planets(z)[0] for z in tt])+Q.topo([q.st]*2,tt); P=U.pred(Y,tt,tb,ob); a,de=np.radians(q.ra0),np.radians(q.dec0); e1=np.array([-np.sin(a),np.cos(a),0]); e2=np.array([-np.sin(de)*np.cos(a),-np.sin(de)*np.sin(a),np.cos(de)]); u1=L.uv(np.array([q.ra1]),np.array([q.dec1]))[0]
            X0,Y0=(P[:,0]@e1).reshape(c.shape),(P[:,0]@e2).reshape(c.shape); s=np.where(good,X0**2+Y0**2+1e3*(P[:,0]@u0[h]<0).reshape(c.shape),9.); i,j=np.unravel_index(s.argmin(),s.shape)
            # two Newton steps on local plane
            i0,j0=min(max(i,1),len(r)-2),min(max(j,1),len(v)-2); gx=np.array([[(X0[i0+1,j0]-X0[i0-1,j0])/2,(X0[i0,j0+1]-X0[i0,j0-1])/2],[(Y0[i0+1,j0]-Y0[i0-1,j0])/2,(Y0[i0,j0+1]-Y0[i0,j0-1])/2]])
            try: st=-np.linalg.solve(gx,[X0[i0,j0],Y0[i0,j0]])
            except np.linalg.LinAlgError: continue
            if np.abs(st).max()>2.5 or not np.isfinite(st).all(): continue
            M1,M2=((P[:,1]-P[:,0])@e1).reshape(c.shape),((P[:,1]-P[:,0])@e2).reshape(c.shape); lin=lambda F:F[i0,j0]+st[0]*(F[i0+1,j0]-F[i0-1,j0])/2+st[1]*(F[i0,j0+1]-F[i0,j0-1])/2; m1,m2=(u1-u0[h])@e1,(u1-u0[h])@e2; mv=np.hypot(m1,m2)*AS; dm=np.hypot(lin(M1)-m1,lin(M2)-m2)*AS
            chi=float(cs(np.clip(lr[i0]+st[0]*(lr[1]-lr[0]),lr[0],lr[-1]),np.clip(v[j0]+st[1]*(v[1]-v[0]),v[0],v[-1]))[0,0])
            if dm>1.8+.03*mv or chi>25: continue
            y=Y.reshape(*c.shape,6); yy=y[i0,j0]+st[0]*(y[i0+1,j0]-y[i0-1,j0])/2+st[1]*(y[i0,j0+1]-y[i0,j0-1])/2; hr=np.linalg.norm(yy[:3]); out.append((int(q.tid),q.trk,q.st,q.t0-tb,q.mag,dm,chi,yy))
    return out,tb,G
def run(sid,W,sh,TB,verb=True):
    C,tb,G=cands(sid,W,sh,TB); P=Q.planets(tb); V=Q.planets(tb+.5)[0]-Q.planets(tb-.5)[0]; base=L.Set().gaia([sid]); b0=None; F=[]; T0=time.time()
    for q in C:
        S=copy.deepcopy(base); S.ground(q[0],shift=sh); y=q[7]+np.r_[P[0],V]
        try: f=L.solve(S,y,tb,it=16)
        except Exception: continue
        if b0 is None:
            try: b0=L.solve(base,y,tb)['chi2']
            except Exception: b0=0
        n=len(S.t[-1]); e=L.elems(f).iloc[0]
        if f['chi2']-b0<4*n+8 and e.q>.2 and e.e<1: F.append((f['chi2']-b0,n,q,S,f,e))
    F.sort(key=lambda z:z[0]/z[1]); print(sid,'G %.2f'%G,'tracklets that fit place and motion',len(C),'joint orbits',len(F),'%.0f s'%(time.time()-T0),flush=True); best=None
    for z in F[:60]:
        try:
            if W>150:                                                           # long nets: a second tracklet within 700 d first, the full arc only then
                s,acc=L.grow([sid],shift=sh,verb=False,maxsig=400.,WW=(60,250,700),init=(copy.deepcopy(z[3]),z[4],{sid,z[2][0]},[]))
                if not acc:
                    if best is None: best=(s,acc,z)
                    continue
            s,acc=L.grow([sid],shift=sh,verb=False,maxsig=400.,WW=(20,60,150,500,2600),init=(z[3],z[4],{sid,z[2][0]},[]))
        except Exception: continue
        if best is None or len(acc)>len(best[1]): best=(s,acc,z)
        if len(acc)>=2: print('   FOUND start',z[2][1],z[2][2],'dt %.1f'%z[2][3],'then',len(acc),[(a[0],a[1],'%.0f d'%(a[2]-s['t0']),'%.0f"'%a[5]) for a in acc][:12],L.show(s),flush=True)
        if len(acc)>=4: break
    if best: s,acc,z=best; print('   best: %d more, start %s:%s dt %.1f %s'%(len(acc),z[2][1],z[2][2],z[2][3],L.show(s)),flush=True); json.dump(dict(id=sid,start=z[2][1]+':'+z[2][2],acc=[list(map(str,a)) for a in acc],y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof'],labels=[str(l) for l in s['lab']],njoint=len(F),H=float('nan')),open(D+(f'wide_{sh:g}_{-sid}.json' if W<=150 else f'far_{sh:g}_{-sid}.json'),'w'))
    return best
if __name__=='__main__':
    W,sh=float(sys.argv[1]),float(sys.argv[2]); TB=L.table(sh)
    if sys.argv[3]=='all': c=pd.read_csv(D+'class.csv').sort_values('t0'); ids=[x for x in c.source_id[~c.known] if x not in (-4162401559,-4163320937)][int(sys.argv[4])::int(sys.argv[5])]
    else: ids=[int(x) for x in sys.argv[3:]]
    for x in ids:
        try: run(x,W,sh,TB)
        except Exception as e: print(x,'fail',repr(e)[:120],flush=True)
    print('done')
