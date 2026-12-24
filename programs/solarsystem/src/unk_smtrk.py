"""Unmatched Gaia tracks in the object table of SkyMapper DR4: objects seen in one night only (rms_epoch below 0.3 d) near the places allowed by Gaia, in pairs of different epochs (same night or another night) that one orbit joins to the Gaia track. unk_smtrk.py W SHIFT [ids]
SHIFT: null test, objects moved by SHIFT degrees in right ascension."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,os,copy,requests,hashlib,time,unk_link as L,unk_orb as U,unk_fit as F; from scipy.spatial import cKDTree; D='data/solarsystem/unk/'; AS=L.AS; W=float(sys.argv[1]); SH=float(sys.argv[2]); C_=D+'decam/sm/'; os.makedirs(C_,exist_ok=True); TT=69.184/86400; DEG=np.pi/180
def sq(q):
    f=C_+hashlib.md5(q.encode()).hexdigest()+'.csv'
    if not os.path.exists(f):
        for k in range(4):
            try:
                r=requests.get('https://api.skymapper.nci.org.au/public/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='200000',QUERY=q),timeout=280)
                if r.ok and r.text[:5]!='<?xml': open(f,'w').write(r.text); break
                print(r.status_code,r.text[-200:].replace('\n',' '),flush=True)
            except requests.RequestException as e: print(type(e).__name__,flush=True)
            time.sleep(5*(k+1))
        else: return None
    d=pd.read_csv(f); d.columns=[c.lower().split('.')[-1] for c in d.columns]; return d
X=pd.concat([sq(f"select image_id,date,ra,decl,exp_time,filter,img_qual from dr4.images where date between {a} and {a+60} and exp_time>15") for a in range(56840,58940,60)]).drop_duplicates('image_id'); X['t']=X.date-55197+X.exp_time/2/86400+TT; X=X.sort_values('t').reset_index(drop=True); cx=L.uv(X.ra.values,X.decl.values)
def add(S,m,sig=.35):
    a,d=np.radians(m.ra),np.radians(m.dec); t=m.t; o=L.Q.planets(t)[3]+L.Q.topo(['Q55'],np.array([t]))[0]; S.add([t],o[None],L.uv(np.array([m.ra]),np.array([m.dec])),np.array([[-np.sin(a),np.cos(a),0]]),np.array([[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]]),[sig],[sig],['S%d'%m.oid]); return S
OUT={}
if __name__=='__main__':
    c=pd.read_csv(D+'class.csv').set_index('source_id'); ids=[int(v) for v in sys.argv[3:]] or [x for x in c.index[~c.known] if x not in (-4162401559,-4163320937)]
    for sid in ids:
        g=F.load([sid]); G=g.g_mag.mean() if g.g_mag.notna().any() else 20.45; d,te,dof=U.fit(g,rho=np.geomspace(.05,6,120),rd=np.linspace(-.022,.022,121),sal=U.salof(g),sac=.6); d=d[np.isfinite(d.chi2)]; b=d[(d.chi2-d.chi2.min()<12)&(d.e<1.)&(d.q>.1)]; Y=b[[f'y{k}' for k in range(6)]].values
        if len(Y)<60: import unk_itf as I; Y,te,_,_=I.samples(g)
        tb=float(L.E.tcb2tdb(np.array([te]))[0]); u0=L.uv(g.ra.values[:1],g.dec.values[:1])[0]; k=np.arange(*np.searchsorted(X.t.values,[tb-W,tb+W])); k=k[(cx[k]@u0)>np.cos(np.radians(3+.8*W))]
        if not len(k): continue
        T_=X.t.values[k]; P=L.Q.planets(tb); vs=L.Q.planets(tb+.5)[0]-L.Q.planets(tb-.5)[0]; ob=np.array([L.Q.planets(t)[3]-L.Q.planets(t)[0] for t in T_])+L.Q.topo(['Q55']*len(k),T_); pr=U.pred(Y,T_,tb,ob); s=np.einsum('nmk,mk->nm',pr,cx[k])>np.cos(np.radians(1.55)); use=np.flatnonzero(s.mean(0)>.03)
        if not len(use): continue
        # cones that cover the allowed places at the used images
        pts=pr[:,use][s[:,use]]; cen=[]; left=pts
        while len(left) and len(cen)<40: q=left[0]; cen.append(q); left=left[(left@q)<np.cos(.45*DEG)]
        M=[]; lo,hi=X.date.values[k[use]].min()-.02,X.date.values[k[use]].max()+.02
        for q in cen:
            m=sq(f"select object_id as oid,raj2000 as ra,dej2000 as dec,mean_epoch,rms_epoch,flags,g_psf,r_psf,i_psf,z_psf,class_star from dr4.master where 1=contains(point('ICRS',raj2000,dej2000),circle('ICRS',{np.degrees(np.arctan2(q[1],q[0]))%360:.3f},{np.degrees(np.arcsin(q[2])):.3f},0.5)) and rms_epoch<0.3 and mean_epoch between {lo:.3f} and {hi:.3f}")
            if m is not None and len(m): M.append(m)
        if not M: print(sid,'G %.2f'%G,'images',len(use),'no single-night objects',flush=True); continue
        M=pd.concat(M).drop_duplicates('oid'); M['mag']=M[['r_psf','g_psf','i_psf','z_psf']].bfill(axis=1).iloc[:,0].astype(float); M=M[M.mag.notna()&((M.mag-G).abs()<1.6)&(M['flags']<4)].reset_index(drop=True); M['t']=M.mean_epoch-55197+TT; M['ra']=(M.ra+SH/np.cos(np.radians(M.dec)))%360; um=L.uv(M.ra.values,M.dec.values); J=np.full(len(M),-1)
        for h,(t,u) in enumerate(zip(M.t,um)):
            z=np.abs(T_[use]-t).argmin(); p=pr[:,use[z]]
            if abs(T_[use][z]-t)>.02: continue
            dd=np.linalg.norm(p-u,axis=1)*AS; j=dd.argmin()
            if dd[j]<70: J[h]=j
        M['j']=J; ok=J>=0; M,um=M[ok].reset_index(drop=True),um[ok]; base=L.Set().gaia([sid]); R=[]; ntry=0; b0=None
        if len(M)>1:
            tt=np.unique(M.t.values); o_=np.array([L.Q.planets(t)[3]-L.Q.planets(t)[0] for t in tt])+L.Q.topo(['Q55']*len(tt),tt); pt=U.pred(Y,tt,tb,o_); it=np.searchsorted(tt,M.t.values)
            for a in range(len(M)):
                pa=pt[:,it[a]]; da=np.linalg.norm(pa-um[a],axis=1)*AS; near=np.argsort(da)[:12]
                for h in np.flatnonzero(M.t.values>M.t.values[a]+.0004):
                    db=np.linalg.norm(pt[near,it[h]]+(um[a]-pa[near])-um[h],axis=1)*AS; mv=np.linalg.norm(pt[near[0],it[h]]-pa[near[0]])*AS; q=db.argmin()
                    if db[q]>1.5+min(.12*mv,240) or abs(M.mag[a]-M.mag[h])>1.2 or np.linalg.norm(um[a]-um[h])*AS<.3: continue
                    ntry+=1; S=copy.deepcopy(base); add(S,M.iloc[a]); add(S,M.iloc[h]); y0=Y[near[q]]+np.r_[P[0],vs]
                    try: f=L.solve(S,y0,tb,it=14)
                    except Exception: continue
                    if b0 is None: b0=L.solve(base,y0,tb)['chi2']
                    e=L.elems(f).iloc[0]
                    if f['chi2']-b0<16 and e.q>.05: R.append(dict(chi=f['chi2']-b0,a=e.a,e=e.e,i=e.i,q=e.q,oa=int(M.oid[a]),ob=int(M.oid[h]),ta=M.t[a],tb=M.t[h],ma=M.mag[a],mb=M.mag[h],raa=M.ra[a],deca=M.dec[a],rab=M.ra[h],decb=M.dec[h],t0=tb,y=f['y'].tolist()))
        R=sorted(R,key=lambda r:r['chi']); print(sid,'G %.2f'%G,'orbits',len(Y),'images',len(use),'cones',len(cen),'objects near the surface',len(M),'pairs tried',ntry,'fits',len(R),flush=True)
        for r in R[:6]: print('    chi2 +%.1f a %.3f e %.3f i %.2f q %.2f | dt %.3f %.3f mag %.2f %.2f | %.5f %.5f'%(r['chi'],r['a'],r['e'],r['i'],r['q'],r['ta']-tb,r['tb']-tb,r['ma'],r['mb'],r['raa'],r['deca']),flush=True)
        OUT[str(sid)]=R[:60]; json.dump(OUT,open(D+f'decam/smtrk_{SH:g}.json','w'))
    print('done')
