"""Unmatched Gaia tracks in the NOIRLab Source Catalog DR2: measurements that exist in one night only, on the surface of places allowed by Gaia, in two or more DECam exposures of a night with the predicted motion; then joint fit with the Gaia track, then growth through every other exposure and the MPC tracklets.
unk_nsctrk.py W SHIFT [ids]   SHIFT: null test, all measurements moved by SHIFT degrees in right ascension"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,copy,unk_nsc as N,unk_link as L,unk_orb as U,unk_fit as F; from scipy.spatial import cKDTree; D='data/solarsystem/unk/'; AS=L.AS; W=float(sys.argv[1]); SH=float(sys.argv[2]); X=N.exposures(); X=X.assign(t=X.mjd-55197+X.exptime/2/86400+N.TT).sort_values('t').reset_index(drop=True); X['night']=np.floor(X.t-.2-.0).astype(int); cx=L.uv(X.ra.values,X.dec.values); FOV=np.where(X.instrument.astype(str).str.contains('c4d|decam',case=False),1.1,.75); BASE='c4d_190808_005126'
def meas(e):
    m=N.sql(f"select m.measid,m.ra,m.dec,m.mag_auto,m.filter,m.fwhm,m.flags,m.raerr,m.decerr,o.ndet,o.deltamjd from nsc_dr2.meas m join nsc_dr2.object o on m.objectid=o.id where m.exposure='{e}' and o.ndet<=4 and o.deltamjd<0.4",to=290)
    if m is None or not len(m): return None
    m=m[(m['flags']<4)&(m.fwhm<4)].reset_index(drop=True); m['ra']=(m.ra+SH/np.cos(np.radians(m.dec)))%360; return m
def add(S,x,m,sig=.15):
    a,d=np.radians(m.ra),np.radians(m.dec); o=L.Q.planets(x.t)[3]+L.Q.topo(['W84'],np.array([x.t]))[0]; S.add([x.t],o[None],L.uv(np.array([m.ra]),np.array([m.dec])),np.array([[-np.sin(a),np.cos(a),0]]),np.array([[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]]),[sig],[sig],['N'+x.exposure]); return S
OUT={}
c=pd.read_csv(D+'class.csv').set_index('source_id'); ids=[int(v) for v in sys.argv[3:]] or [x for x in c.index[~c.known] if x not in (-4162401559,-4163320937)]
for sid in ids:
    g=F.load([sid]); G=g.g_mag.mean() if g.g_mag.notna().any() else 20.45; d,te,dof=U.fit(g,rho=np.geomspace(.05,6,120),rd=np.linspace(-.022,.022,121),sal=U.salof(g),sac=.6); d=d[np.isfinite(d.chi2)]; b=d[(d.chi2-d.chi2.min()<12)&(d.e<1.)&(d.q>.1)]; Y=b[[f'y{k}' for k in range(6)]].values
    if len(Y)<60: import unk_itf as I; Y,te,_,_=I.samples(g)
    tb=float(L.E.tcb2tdb(np.array([te]))[0]); u0=L.uv(g.ra.values[:1],g.dec.values[:1])[0]; k=np.arange(*np.searchsorted(X.t.values,[tb-W,tb+W])); k=k[(cx[k]@u0)>np.cos(np.radians(2.5+.8*W))]
    if not len(k): continue
    P=L.Q.planets(tb); vs=L.Q.planets(tb+.5)[0]-L.Q.planets(tb-.5)[0]; ob=np.array([L.Q.planets(t)[3]-L.Q.planets(t)[0] for t in X.t.values[k]])+L.Q.topo(['W84']*len(k),X.t.values[k]); pr=U.pred(Y,X.t.values[k],tb,ob); s=np.einsum('nmk,mk->nm',pr,cx[k])>np.cos(np.radians(FOV[k])); use=np.flatnonzero(s.mean(0)>.03); C=[]
    for q in use:
        x=X.iloc[k[q]]; m=meas(x.exposure)
        if m is None: continue
        um=L.uv(m.ra.values,m.dec.values); T=cKDTree(pr[:,q]); sp=T.query(pr[:,q],k=min(5,len(Y)))[0][:,-1]; dd,j=T.query(um); ok=(dd<1.3*sp[j]+8/AS)&(np.abs(m.mag_auto-G)<1.6); C.append((q,x,m[ok].assign(j=j[ok],d=dd[ok]*AS),um[ok]))
    base=L.Set().gaia([sid]); ntry=0; R=[]; b0=None; tm=len(use)
    for a in range(len(C)):
        for h in range(a+1,len(C)):
            qa,xa,ma,ua=C[a]; qb,xb,mb,ub=C[h]; dt=xb.t-xa.t
            if not(.0005<dt<.45) or not len(ma) or not len(mb): continue
            Tb=cKDTree(ub); mv=pr[ma.j.values,qb]-pr[ma.j.values,qa]
            for i in range(len(ma)):
                for z in Tb.query_ball_point(ua[i]+mv[i],(1.0+.12*np.linalg.norm(mv[i])*AS)/AS):
                    if np.linalg.norm(ub[z]-ua[i])*AS<.35 or abs(ma.mag_auto.values[i]-mb.mag_auto.values[z])>.8+.4*(xa['filter']!=xb['filter']): continue
                    ntry+=1; S=copy.deepcopy(base); add(S,xa,ma.iloc[i]); add(S,xb,mb.iloc[z]); y0=Y[ma.j.values[i]]+np.r_[P[0],vs]
                    try: f=L.solve(S,y0,tb,it=14)
                    except Exception: continue
                    if b0 is None:
                        try: b0=L.solve(base,y0,tb)['chi2']
                        except Exception: b0=f['dof']
                    e=L.elems(f).iloc[0]
                    if f['chi2']-b0<16 and e.q>.05: R.append(dict(chi=f['chi2']-b0,a=e.a,e=e.e,i=e.i,q=e.q,expa=xa.exposure,expb=xb.exposure,ma=ma.mag_auto.values[i],mb=mb.mag_auto.values[z],raa=ma.ra.values[i],deca=ma.dec.values[i],dt=xa.t-tb,y=f['y'].tolist()))
    R=sorted(R,key=lambda r:r['chi']); print(sid,'G %.2f'%G,'orbits',len(Y),'exposures',tm,'measured',len(C),'near the surface',sum(len(v[2]) for v in C),'pairs tried',ntry,'fits',len(R),flush=True)
    for r in R[:6]: print('    chi2 +%.1f a %.3f e %.3f i %.2f q %.2f | %s %.2f, %s %.2f | %.5f %.5f dt %.2f'%(r['chi'],r['a'],r['e'],r['i'],r['q'],r['expa'][4:17]+r['expa'][-5:],r['ma'],r['expb'][4:17]+r['expb'][-5:],r['mb'],r['raa'],r['deca'],r['dt']),flush=True)
    OUT[str(sid)]=R[:60]; json.dump(OUT,open(D+f'decam/nsctrk_{SH:g}.json','w'))
print('done')
