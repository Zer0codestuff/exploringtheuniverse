"""Growth of an orbit found by Gaia plus TESS or DECam: alternately MPC isolated tracklets (unk_link.grow) and single measurements of the NOIRLab Source Catalog. unk_grow2.py ID tess|nsc [SHIFT_DAYS]
SHIFT: null test, both archives moved in time. Rule for a DECam measurement: inside 4 sigma of the predicted ellipse, magnitude within 1.2 of the expected, source seen in one night only, joint chi2 rises by less than 9 for the 2 numbers, and fewer than 0.03 field sources of the same kind expected in the ellipse."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,unk_link as L,unk_nsc as N,unk_ztf as Z; D='data/solarsystem/unk/'; AS=L.AS
FOV=1.1; CHMAX=.03
def seed(sid,kind):
    if kind=='tess':
        q=json.load(open(D+f'tesstrk/orb_{-sid}.json')); import unk_tessgrow as TG,unk_tesstrk as T; tp=T.tpos(q['t0']-30,q['t0']+30); s,z,S=TG.joint(sid,q['pieces'],q['y'],q['t0'],tp); return S,s
    q=json.load(open(D+'decam/nsctrk_0.json'))[str(sid)][0]; X=ex(); S=L.Set().gaia([sid]); g=L.F.load([sid]); 
    for e,m in ((q['expa'],q['ma']),(q['expb'],q['mb'])):
        x=X[X.exposure==e].iloc[0]; u=N.near(q['raa'],q['deca'],90/3600,x.mjd-.002,x.mjd+.002); u=u.iloc[[(u.mag_auto-m).abs().argmin()]]; put(S,x,u.iloc[0]); print('seed',e,'%.5f %.5f mag %.2f flags %d fwhm %.2f'%(u.ra.iloc[0],u.dec.iloc[0],u.mag_auto.iloc[0],u['flags'].iloc[0],u.fwhm.iloc[0]))
    t0=float(L.E.tcb2tdb(np.array([g.epoch.mean()]))[0]); tb=q.get('tb'); t0=T0 if (T0:=q.get('t0')) else x.t-q['dt'] if 0 else X[X.exposure==q['expa']].iloc[0].t-q['dt']; return S,L.solve(S,np.array(q['y']),t0,it=30)
_X=None
def ex(sh=0.):
    global _X
    if _X is None: X=N.exposures(); _X=X.assign(t=X.mjd-55197+X.exptime/2/86400+N.TT).sort_values('t').reset_index(drop=True)
    return _X.assign(t=_X.t+sh)
def put(S,x,m,sig=.12):
    a,d=np.radians(m.ra),np.radians(m.dec); o=L.Q.planets(x.t)[3]+L.Q.topo(['W84'],np.array([x.t-SH]))[0]; S.add([x.t],o[None],L.uv(np.array([m.ra]),np.array([m.dec])),np.array([[-np.sin(a),np.cos(a),0]]),np.array([[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]]),[sig],[sig],['N'+x.exposure]); return S
SH=0.
def Habs(sid,s):
    g=L.F.load([sid]); G=g.g_mag.mean(); G=20.45 if not np.isfinite(G) else G; o=g[['x_gaia','y_gaia','z_gaia']].values[:1]/L.E.K; t=L.E.tcb2tdb(g.epoch.values[:1]); c,J,r=L.predict(s,t,o); x=o+c*r[:,None]; h=x-np.array([L.Q.planets(t[0])[0]]); R=np.linalg.norm(h); al=np.degrees(np.arccos((c*h).sum()/R)); return G-5*np.log10(R*r[0])-Z.phase(al)
def nscstep(sid,S,s,H,used,W,maxsig=150.):
    X=ex(SH); k=X[(X.t>s['t'].min()-W)&(X.t<s['t'].max()+W)&~X.exposure.isin(used)]; 
    if not len(k): return None
    tg=np.arange(k.t.min()-1,k.t.max()+2,1.); o=np.array([L.Q.planets(x)[3] for x in tg]); c,J,r=L.predict(s,tg,o); from scipy.interpolate import CubicSpline as CS; f=CS(tg,c); u=f(k.t.values); u/=np.linalg.norm(u,axis=1)[:,None]; sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,s['C'],J))*AS; ss=np.interp(k.t,tg,sg); k=k.assign(sg=ss)[((u*L.uv(k.ra.values,k.dec.values)).sum(1)>np.cos(np.radians(FOV)))&(ss<maxsig)].sort_values('sg')
    for x in k.itertuples():
        used.add(x.exposure); o=(L.Q.planets(x.t)[3]+L.Q.topo(['W84'],np.array([x.t-SH]))[0])[None]; c,J,r=L.predict(s,np.array([x.t]),o); h=c*r[:,None]+o-L.Q.planets(x.t)[0]; R=np.linalg.norm(h); al=np.degrees(np.arccos((c*h).sum()/R)); G=H+5*np.log10(R*r[0])+Z.phase(al)
        if G>23.6: continue
        ra,de=np.degrees(np.arctan2(c[0,1],c[0,0]))%360,np.degrees(np.arcsin(c[0,2])); e1=np.array([-np.sin(np.radians(ra)),np.cos(np.radians(ra)),0]); e2=np.cross(c[0],e1); B=np.r_[[e1],[e2]]; A=B@J[0].T*AS; V=A@s['C']@A.T+np.eye(2)*.15**2; rad=4*np.sqrt(np.linalg.eigvalsh(V)[1])+30
        m=N.sql(f"select m.measid,m.ra,m.dec,m.mag_auto,m.filter,m.fwhm,m.flags,o.ndet,o.deltamjd from nsc_dr2.meas m join nsc_dr2.object o on m.objectid=o.id where q3c_radial_query(m.ra,m.dec,{ra:.6f},{de:.6f},{rad/3600:.6f}) and m.exposure='{x.exposure}'")
        if m is None or not len(m): continue
        d=(L.uv(m.ra.values,m.dec.values)-c[0])@B.T*AS; x2=np.einsum('ij,jk,ik->i',d,np.linalg.inv(V),d); mv=(m.deltamjd<.6)&(np.abs(m.mag_auto-G)<1.2); dens=mv.sum()/(np.pi*rad**2); ch=dens*np.pi*16*np.sqrt(np.linalg.det(V)); j=np.flatnonzero((x2<16)&mv)
        near=np.hypot(*d.T).min(); print('   NSC %s %s G %.1f sig %.2f arcsec: %d sources, nearest any %.2f, movers in ellipse %d, chance %.3f'%(x.exposure,x.filter,G,x.sg,len(m),near,len(j),ch),flush=True)
        if ch>CHMAX: continue
        for h in j[np.argsort(x2[j])]:
            put(S,pd.Series(dict(t=x.t,exposure=x.exposure)),m.iloc[h]); z=L.solve(S,s['y'],s['t0'],it=20)
            if z['chi2']-s['chi2']<9: print('     ADD off %.2f %.2f mag %.2f'%(d[h,0],d[h,1],m.mag_auto[h]),L.show(z),flush=True); return z
            for a in ('t','o','u','p','q','sp','sq','lab'): getattr(S,a).pop()
    return None
if __name__=='__main__':
    sid,kind=int(sys.argv[1]),sys.argv[2]; S,s=seed(sid,kind); SH=float(sys.argv[3]) if len(sys.argv)>3 else 0.; H=Habs(sid,s); print(sid,'H %.2f'%H,L.show(s),flush=True); used=set(S.lab[-1]) if 0 else {str(l)[1:] for z in S.lab for l in z if str(l)[0]=='N'}; uT={sid}; acc=[]
    for W in (10,20,40,80,160,400,900,2500):
        for it in range(40):
            n0=len(S.t); s,acc=L.grow([sid],shift=SH,verb=False,maxsig=900.,WW=(W,),init=(S,s,uT,acc)); 
            if len(S.t)>n0: print('  MPC',[(a[0],a[1],round(a[2]-s['t0'],1),round(a[7],1)) for a in acc[-(len(S.t)-n0):]],L.show(s),flush=True)
            z=nscstep(sid,S,s,H,used,W)
            if z is None: break
            s=z; used={u for u in used if u in {str(l)[1:] for z_ in S.lab for l in z_}}
        print(' W',W,'data sets',len(S.t),L.show(s),flush=True)
    if not SH: lab=np.concatenate(S.lab); json.dump(dict(id=sid,y=s['y'].tolist(),t0=s['t0'],C=s['C'].tolist(),chi2=s['chi2'],dof=s['dof'],H=H,labels=[str(x) for x in lab],acc=[list(map(str,a)) for a in acc]),open(D+f'grow2_{-sid}.json','w'))
