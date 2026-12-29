"""Repeats the orbits, the leave-one-out test, three links with their null and the comparison with the catalogue, all from data downloaded again:
Gaia DR4 rows (ESA archive), isolated tracklet file, orbit file, observatory codes and published observations (Minor Planet Center, read only), planets (JPL DE440s). About 300 MB, 15 to 30 minutes, 4 GB of memory.
Files used from this folder: data/states.json and data/eighth_body.json (start values of the orbits), data/tracklets.csv (only if a tracklet has left the public file since), data/tracks.csv, data/orbits.csv, data/ephemeris_2027.csv."""
import gzip,io,json,os,sys,time,warnings; warnings.filterwarnings('ignore')
import numpy as np,pandas as pd,requests; from scipy.integrate import solve_ivp; from scipy.interpolate import CubicSpline; from jplephem.spk import SPK
H=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(H,'cache'); os.makedirs(C,exist_ok=True); JD=2455197.5; AU=149597870.7; CL=299792.458*86400/AU; AS=206264.806; bad=[]
def claim(ok,text): print(('OK    ' if ok else 'FAIL  ')+text,flush=True); bad.append(text) if not ok else None
def cached(name,url,call=None,tries=6,**k):
    p=os.path.join(C,name)
    for a in range(tries):
        if os.path.exists(p): return p
        try:
            r=(call or requests.get)(url,timeout=600,**k)
            if r.status_code==200: open(p+'.part','wb').write(r.content); os.replace(p+'.part',p)
        except requests.RequestException: pass
        if not os.path.exists(p): time.sleep(8*(a+1))
    raise RuntimeError('no answer from '+url)
# ---------------------------------------------------------------- planets, orbits, places
K=SPK.open(cached('de440s.bsp','https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp')); GM=np.array([132712440041.279419,22031.868551,324858.592,398600.435507,4902.800118,42828.375816,126712764.1,37940584.8418,5794556.4,6836527.10058])*86400**2/AU**3
def raw(t): j=np.asarray(t)+JD; b=K[0,3].compute(j); return np.array([K[0,10].compute(j),K[0,1].compute(j)[:3],K[0,2].compute(j)[:3],b+K[3,399].compute(j)[:3],b+K[3,301].compute(j)[:3]]+[K[0,i].compute(j) for i in range(4,9)])/AU
g_=np.arange(-3000.,6800.,.25); PL=CubicSpline(g_,raw(g_).transpose(2,0,1),axis=0,extrapolate=False); VS=PL.derivative()      # 2001 to 2028; not a number outside
def rhs(t,y):
    Y=y.reshape(-1,6); P=PL(t); d=P[:,None]-Y[None,:,:3]; r2=(d**2).sum(2); a=(GM[:,None,None]*d/(r2**1.5)[:,:,None]).sum(0); s=-d[0]; r=np.sqrt(r2[0]); v=Y[:,3:]-VS(t)[0]; g=GM[0]/CL**2/r[:,None]**3
    a+=g*((4*GM[0]/r[:,None]-(v**2).sum(1)[:,None])*s+4*(s*v).sum(1)[:,None]*v); return np.hstack([Y[:,3:],a]).ravel()
def prop(t0,Y,ts):
    o=np.zeros((len(ts),)+Y.shape)
    for q in (ts>=t0,ts<t0):
        if q.any(): i=np.flatnonzero(q); i=i[np.argsort(abs(ts[i]-t0))]; o[i]=solve_ivp(rhs,(t0,ts[i[-1]] if ts[i[-1]]!=t0 else t0+1e-9),Y.ravel(),method='DOP853',rtol=1e-11,atol=1e-14,t_eval=ts[i],max_step=20).y.T.reshape(len(i),*Y.shape)
    return o
def sky(Y,t0,t,obs):
    tu,iu=np.unique(t,return_inverse=True); X=prop(t0,Y,tu)[iu]; d=X[:,:,:3]-obs[:,None]; r=np.linalg.norm(d,axis=2)
    for _ in range(2): d=X[:,:,:3]-(r/CL)[:,:,None]*X[:,:,3:]-obs[:,None]; r=np.linalg.norm(d,axis=2)
    u=d/r[:,:,None]; S=PL(t)[:,0]; h=obs-S; ro=np.linalg.norm(h,axis=1); e=(h/ro[:,None])[:,None]; q=X[:,:,:3]-S[:,None]; q/=np.linalg.norm(q,axis=2)[:,:,None]; g=2*9.8706e-9/ro[:,None]/(1+(q*e).sum(2)); u=u+g[:,:,None]*((u*q).sum(2)[:,:,None]*e-(e*u).sum(2)[:,:,None]*q); return u/np.linalg.norm(u,axis=2)[:,:,None],r      # light time, bending by the Sun
uv=lambda r,d:np.stack([np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))],-1)
SITE={}
for l in open(cached('ObsCodes.html','https://www.minorplanetcenter.net/iau/lists/ObsCodes.html')):
    try: SITE[l[:3]]=(np.radians(float(l[4:13])),float(l[13:21]),float(l[21:30]))
    except ValueError: pass
def topo(st,t):
    import erfa; out=np.zeros((len(t),3))
    for k,(s,x) in enumerate(zip(st,t)):
        if s not in SITE: continue
        lo,c,z=SITE[s]; ut=x-69.184/86400; th=erfa.gst06a(JD,ut,JD,x)+lo; out[k]=erfa.pnm06a(JD,x).T@np.array([c*np.cos(th),c*np.sin(th),z])*6378.137/AU
    return out
# ---------------------------------------------------------------- data
S0=json.load(open(os.path.join(H,'data/states.json'))); E8=json.load(open(os.path.join(H,'data/eighth_body.json'))); ids=[g for s in S0 for g in s['gaia']]+E8['gaia']
q=f"select source_id,transit_id,epoch,ra,dec,position_angle_scan,x_gaia,y_gaia,z_gaia,g_mag from gaiadr4.sso_observation where source_id in ({','.join(map(str,ids))})"
G=pd.read_csv(cached('gaia.csv','https://gea.esac.esa.int/tap-server/tap/sync',call=requests.post,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))).dropna(subset=['ra','dec']).sort_values('epoch'); print(f'Gaia: {len(G)} positions of {G.source_id.nunique()} unidentified sources')
claim(G.source_id.nunique()==len(ids),f'all {len(ids)} Gaia sources of the {len(S0)} bodies and of the 20th unnamed one are in the archive')
def itf_part(b):
    b=np.frombuffer(b,'S1'); nl=np.flatnonzero(b==b'\n'); st=np.r_[0,nl[:-1]+1]; ok=nl-st==80; st=st[ok]; f=lambda a,z:np.lib.stride_tricks.sliding_window_view(b,z-a)[st+a].copy().view(f'S{z-a}').ravel()
    num=lambda x:pd.to_numeric(pd.Series(np.char.strip(np.char.decode(x,'latin1'))),errors='coerce').values
    y=num(f(15,19)); fl=f(14,15); k=(y>=2002)&(y<=2026)&~np.isin(fl,[b'R',b'r',b's',b'v',b'x']); st=st[k]; y=y[k].astype(int); m,d=num(f(20,22)),num(f(23,32)); D0=(pd.to_datetime(dict(year=y,month=m,day=1),errors='coerce')-pd.Timestamp('2010-01-01')).dt.days.values
    sg=np.where(f(44,45)==b'-',-1,1); s=num(f(51,56)); return pd.DataFrame(dict(trk=pd.Series(np.char.strip(f(5,12)),dtype=object),st=pd.Series(f(77,80),dtype=object),t=D0+d-1+69.184/86400,ra=15*(num(f(32,34))+num(f(35,37))/60+num(f(38,44))/3600),dec=sg*(num(f(45,47))+num(f(48,50))/60+np.nan_to_num(s)/3600))).dropna()
def itf():
    R=[]; rest=b''
    with gzip.open(cached('itf.txt.gz','https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz')) as g:
        while True:
            c=g.read(60_000_000)
            if not c: break
            c=rest+c; i=c.rfind(b'\n')+1; rest=c[i:]; R.append(itf_part(c[:i]))
    for x in ('trk','st'):
        u=pd.api.types.union_categoricals([pd.Categorical(r[x]) for r in R]); n=0
        for r in R: r[x]=u.codes[n:n+len(r)]; n+=len(r)
        NAME[x]=u.categories.str.decode('latin1').values.astype(str)
    o=pd.concat(R,ignore_index=True); R.clear(); o=o.sort_values(['st','trk','t'],ignore_index=True); new=(o.st!=o.st.shift())|(o.trk!=o.trk.shift())|(o.t-o.t.shift()>.5); o['id']=new.cumsum().astype('int32'); return o
NAME={}
IT=itf(); print(f'isolated tracklet file: {len(IT)} positions in {IT.id.max()} tracklets'); a,b=IT.groupby('id').first(),IT.groupby('id').last(); TR=pd.DataFrame(dict(trk=NAME['trk'][a.trk],st=NAME['st'][a.st],t0=a.t,t1=b.t,ra0=a.ra,dec0=a.dec,ra1=b.ra,dec1=b.dec)); TR=TR[TR.t1-TR.t0>.003]; FI=np.flatnonzero(np.r_[True,np.diff(IT.id.values)>0]); LA=np.r_[FI[1:],len(IT)]; ROW=lambda i:IT.iloc[FI[i-1]:LA[i-1]].assign(st=lambda q:NAME['st'][q.st],trk=lambda q:NAME['trk'][q.trk]); SH=pd.read_csv(os.path.join(H,'data/tracklets.csv'),dtype=dict(tracklet=str,site=str))
class Obs:
    def __init__(s): s.b=[]
    def gaia(s,sid):
        g=G[G.source_id==sid]; t=g.epoch.values-1.550505e-8*(g.epoch.values+JD-2443144.5003725); P=np.radians(g.position_angle_scan.values); a,d=np.radians(g.ra.values),np.radians(g.dec.values); e1=np.c_[-np.sin(a),np.cos(a),0*a]; e2=np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)]; p=e1*np.sin(P)[:,None]+e2*np.cos(P)[:,None]; w=-e1*np.cos(P)[:,None]+e2*np.sin(P)[:,None]
        al=((g.ra-g.ra.mean())*np.cos(np.radians(g.dec.mean()))*np.sin(P)+(g.dec-g.dec.mean())*np.cos(P)).values*3600; R=[]; tr=g.transit_id.values; sg=np.zeros(len(g))      # scatter inside the transits plus 2 mas common to one transit
        for k in np.unique(tr):
            i=tr==k
            if i.sum()>=4: x=t[i]-t[i].mean(); R.append(((al[i]-np.polyval(np.polyfit(x,al[i],1),x))**2).sum()/(i.sum()-2))
        s0=np.sqrt(np.median(R)) if R else .012
        for k in np.unique(tr): i=tr==k; sg[i]=np.sqrt(max(s0,.003)**2+.002**2*i.sum())
        s.b.append((t,g[['x_gaia','y_gaia','z_gaia']].values/(1+1.550505e-8),uv(g.ra.values,g.dec.values),p,w,sg,np.full(len(g),.6),f'G{sid}')); return s
    def ground(s,o,name,shift=0.,sig=.5): t=o.t.values+shift; a,d=np.radians(o.ra.values),np.radians(o.dec.values); s.b.append((t,PL(t)[:,3]+topo(o.st.values,t),uv(o.ra.values,o.dec.values),np.c_[-np.sin(a),np.cos(a),0*a],np.c_[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],np.full(len(t),sig),np.full(len(t),sig),name)); return s
    def arr(s): return [np.concatenate([x[k] for x in s.b]) for k in range(7)]
ST=np.r_[np.full(3,1e-6),np.full(3,1e-8)]
def lin(S,y,t0):
    t,o,u,p,w,sp,sw=S.arr(); D,_=sky(np.vstack([y,y+np.diag(ST)]),t0,t,o); f=lambda k:np.stack([((D[:,k]-u)*p).sum(1)*AS/sp,((D[:,k]-u)*w).sum(1)*AS/sw],1).ravel(); r=f(0); return r,np.stack([f(k+1)-r for k in range(6)],1)
def solve(S,y,t0,it=10):
    r,J=lin(S,y,t0); c=r@r; lam=1e-10
    for _ in range(it):
        n=np.sqrt((J**2).sum(0)); dx=-np.linalg.lstsq(np.vstack([J/n,np.sqrt(lam)*np.eye(6)]),np.r_[r,np.zeros(6)],rcond=None)[0]/n
        try: rn,Jn=lin(S,y+dx*ST,t0); cn=rn@rn
        except Exception: cn=np.inf
        if cn<c+1e-9: done=c-cn<1e-3; y,r,J,c=y+dx*ST,rn,Jn,cn; lam=max(lam/100,1e-18)
        else: lam*=100; done=lam>1e4
        if done: break
    n=np.sqrt((J**2).sum(0)); W=np.linalg.pinv(J/n,rcond=1e-14); return dict(y=y,t0=t0,C=(W@W.T)/n[:,None]/n[None],r=r,J=J,chi2=c,dof=len(r)-6)
def elements(y,t0):
    e=np.radians(84381.448/3600); R=np.array([[1,0,0],[0,np.cos(e),np.sin(e)],[0,-np.sin(e),np.cos(e)]]); p,v=R@(y[:3]-PL(t0)[0]),R@(y[3:]-VS(t0)[0]); r=np.linalg.norm(p); a=1/(2/r-v@v/GM[0]); h=np.cross(p,v); ec=np.linalg.norm(np.cross(v,h)/GM[0]-p/r); return a,ec,np.degrees(np.arccos(h[2]/np.linalg.norm(h)))
def tracklet(name,t):
    k,st=name.split(':'); z=TR[(TR.trk==k)&(TR.st==st)]; z=z[abs(z.t0-t)<2]
    if len(z): return ROW(z.index[0])
    print('      note:',name,'is no longer isolated in the public file, the copy in this folder is used'); return None
# ---------------------------------------------------------------- 1. orbits and leave-one-out
print('1. Orbits of the bodies: one orbit through Gaia and all tracklets'); tab=pd.read_csv(os.path.join(H,'data/orbits.csv')).set_index('body'); OR={}; worst=0; nin=0; ntot=0; small=0; gone=0; okc=0; oke=0; mr=0
for s in S0:
    S=Obs(); [S.gaia(g) for g in s['gaia']]
    for n in s['tracklets']:
        k,st=n.split(':'); c=SH[(SH.body==s['body'])&(SH.tracklet==k)&(SH.site==st)].rename(columns=dict(site='st')); o=tracklet(n,c.t.iloc[0]); gone+=o is None; S.ground(c if o is None else o,n)
    f=solve(S,np.array(s['y']),s['t0']); OR[s['body']]=(S,f); e=elements(f['y'],f['t0']); t=S.arr()[0]; i=0; L=[]; rms=0
    for b_ in S.b:                               # leave one tracklet out: the others predict it
        m=2*len(b_[0]); sl=slice(i,i+m); i+=m
        if b_[7][0]=='G' and b_[7][1]=='-': continue
        r=f['r'][sl]; rms=max(rms,.5*np.sqrt(np.mean(r**2))); k=np.ones(len(f['r']),bool); k[sl]=False; J=f['J']; n_=np.sqrt((J[k]**2).sum(0)); W=np.linalg.pinv(J[k]/n_,rcond=1e-14); Cv=(W@W.T)/n_[:,None]/n_[None]; dx=-(W@f['r'][k])/n_; rb=(r+J[sl]@dx).reshape(-1,2).mean(0)*.5; A=J[sl].reshape(-1,2,6).mean(0)*.5; V=A@Cv@A.T; x2=rb@np.linalg.solve(V+np.eye(2)*(.2**2+.25/(m/2)),rb); w=np.sqrt(np.linalg.eigvalsh(V)); worst=max(worst,x2); ntot+=1; small+=w[1]<60 and w[0]<3
    okc+=f['chi2']<f['dof']; mr=max(mr,rms); z=tab.loc[s['body']]; oke+=abs(e[0]-z.a)<.03 and abs(e[1]-z.e)<.01 and abs(e[2]-z.i)<.2
    print(f"   {s['body']} {s['named'] or 'no name':11s} a {e[0]:.4f} e {e[1]:.4f} i {e[2]:7.3f} chi2 {f['chi2']:4.0f}/{f['dof']:3d} arc {np.ptp(t)/365.25:4.1f} yr, {len(s['tracklets'])} tracklets, largest rms of one {rms:.2f} arcsec",flush=True)
claim(okc==len(S0),f'{okc} of {len(S0)} bodies: one orbit fits Gaia (milliarcseconds) and all tracklets, chi2 below the number of degrees of freedom; largest rms of a tracklet {mr:.2f} arcsec'); claim(oke==len(S0),'elements agree with the table'); claim(ntot==111 and worst<11 and small>=109,f'leave one out: {ntot} tracklets predicted without themselves, {small} inside ellipses smaller than 60 x 3 arcsec, worst chi2 {worst:.1f} for 2 numbers')
S=Obs(); [S.gaia(g) for g in E8['gaia']]; q8=pd.DataFrame(E8['obs'])
for n,c in q8.groupby('tracklet'): o=tracklet(f'{n}:{c.st.iloc[0]}',c.t.iloc[0]); S.ground(c if o is None else o,n)
F8=solve(S,np.array(E8['y']),E8['t0']); X8=prop(E8['t0'],F8['y'][None],np.array([6003.]))[0,0]; e=elements(X8,6003.); claim(F8['chi2']<F8['dof'] and abs(e[0]-3.3594)<.002 and abs(e[1]-.3745)<.001 and abs(e[2]-23.67)<.02,f"20th body (first linked by GoodBadBitcoin): two Gaia runs and three tracklets on one orbit, chi2 {F8['chi2']:.0f}/{F8['dof']}, a {e[0]:.3f} e {e[1]:.4f} i {e[2]:.2f} on 9 June 2026")
# ---------------------------------------------------------------- 2. links again, with their null
print('2. Three links again: Gaia plus the first tracklet, then the whole file'); 
def ellipse(f,W,shift,used,mx=400.):
    T=TR[~TR.index.isin(used)]; tt=T.t0.values+shift; k=(tt>W[0])&(tt<W[1]); T=T[k]; tt=tt[k]
    if not len(T): return []
    g=np.arange(tt.min()-1,tt.max()+2.,1.); D,_=sky(np.vstack([f['y'],f['y']+np.diag(ST)]),f['t0'],g,PL(g)[:,3]); c=CubicSpline(g,D[:,0]); J=D[:,1:]-D[:,:1]; sg=np.sqrt(np.einsum('njk,jl,nlk->n',J,f['C'],J))*AS; sf=CubicSpline(g,sg)(tt); u0=uv(T.ra0.values,T.dec0.values); m=c(tt); k=(np.linalg.norm(u0-m,axis=1)*AS<4*sf+60)&(sf<mx); T=T[k]; tt=tt[k]; R=[]
    if not len(T): return []
    n=len(T); t2=np.r_[tt,T.t1.values+shift]; D,_=sky(np.vstack([f['y'],f['y']+np.diag(ST)]),f['t0'],t2,PL(t2)[:,3]+topo(np.r_[T.st.values,T.st.values],t2)); u0,u1=uv(T.ra0.values,T.dec0.values),uv(T.ra1.values,T.dec1.values)
    for h in range(n):
        c0=D[h,0]; e1=np.cross([0,0,1.],c0); e1/=np.linalg.norm(e1); B=np.r_[[e1],[np.cross(c0,e1)]]; J0,J1=(D[h,1:]-c0).T,(D[n+h,1:]-D[n+h,0]).T; d=B@(u0[h]-c0)*AS; A=B@J0*AS; V=A@f['C']@A.T; dv=B@((u1[h]-u0[h])-(D[n+h,0]-c0))*AS; Av=B@(J1-J0)*AS; x2=d@np.linalg.solve(V+np.eye(2)*.36,d); v2=dv@np.linalg.solve(Av@f['C']@Av.T+np.eye(2)*.49,dv)
        if x2<20 and v2<20: R.append((np.sqrt(np.linalg.eigvalsh(V)[1]),T.index[h]))
    return sorted(R)
def link(b,first,shift):
    s=next(x for x in S0 if x['body']==b); S=Obs(); [S.gaia(g) for g in s['gaia']]; c=SH[(SH.body==b)&(SH.tracklet==first)]; o=tracklet(f'{first}:{c.site.iloc[0]}',c.t.iloc[0]); S.ground(c.rename(columns=dict(site='st')) if o is None else o,first); f=solve(S,np.array(s['y']),s['t0'],it=20); used=set(TR[(TR.trk==first)].index); found=[]; tried=0
    for w in (60,250,700,2600):
        while True:
            t=S.arr()[0]; R=ellipse(f,(t.min()-w,t.max()+w),shift,used); hit=False
            for _,i in R:
                tried+=1; used.add(i); o=ROW(i); S.ground(o,o.trk.iloc[0],shift); z=solve(S,f['y'],f['t0'])
                if z['chi2']-f['chi2']<12*len(o): f=z; found.append(f"{o.trk.iloc[0]}:{o.st.iloc[0]}"); hit=True; break
                S.b.pop()
            if not hit: break
    return found,tried
for b,first in (('L','P10zZER'),('K','ZTB5F46'),('M','P10EhUc')):
    f,_=link(b,first,0.); s=next(x for x in S0 if x['body']==b); want=set(s['tracklets'])-{x for x in s['tracklets'] if x.startswith(first)}; claim(len(want&set(f))>=max(2,len(want)-1-gone),f'{b}: from Gaia and {first} alone the file gives {len(f)} more: '+', '.join(f)); n=[link(b,first,h) for h in (9.,-13.,23.)]; claim(sum(len(x[0]) for x in n)==0,f'   same search with the file moved by 9, -13 and 23 days: {[len(x[0]) for x in n]} accepted, {[x[1] for x in n]} tried')
# ---------------------------------------------------------------- 3. is any of them known?
print('3. Places of all catalogued orbits against the bodies'); c36='0123456789ABCDEFGHIJKLMNOPQRSTUV'; R=[]; head=True
for l in gzip.open(cached('MPCORB.DAT.gz','https://www.minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz'),'rt',errors='replace'):
    if head: head=not l.startswith('-----'); continue
    if len(l)>=195: R.append((l[166:194].strip(),l[20:25],l[26:35],l[37:46],l[48:57],l[59:68],l[70:79],l[92:103],l[8:13]))
m=pd.DataFrame(R,columns='name ep M w node i e a H'.split()); [m.__setitem__(c,pd.to_numeric(m[c],errors='coerce')) for c in ('M','w','node','i','e','a','H')]; m=m[(m.a>0)&(m.e<1)]; ep=m.ep.mode()[0]; TE=(pd.Timestamp(c36.index(ep[0])*100+int(ep[1:3]),c36.index(ep[3]),c36.index(ep[4]))-pd.Timestamp('2010-01-01')).days*1.; m=m[m.ep==ep]; print(f'   {len(m)} orbits at the common epoch of the file')
def kepler(m,t):
    M=np.radians(m.M.values)+.01720209895/m.a.values**1.5*(t-TE); e=m.e.values; E=M+e*np.sin(M)
    for _ in range(30): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    x,y=m.a.values*(np.cos(E)-e),m.a.values*np.sqrt(1-e*e)*np.sin(E); w,n,i=(np.radians(m[c].values) for c in ('w','node','i')); X=x*(np.cos(w)*np.cos(n)-np.sin(w)*np.sin(n)*np.cos(i))-y*(np.sin(w)*np.cos(n)+np.cos(w)*np.sin(n)*np.cos(i)); Y=x*(np.cos(w)*np.sin(n)+np.sin(w)*np.cos(n)*np.cos(i))+y*(np.cos(w)*np.cos(n)*np.cos(i)-np.sin(w)*np.sin(n)); Z=x*np.sin(w)*np.sin(i)+y*np.cos(w)*np.sin(i); q=np.radians(84381.448/3600); return np.c_[X,Y*np.cos(q)-Z*np.sin(q),Y*np.sin(q)+Z*np.cos(q)]
dt=np.array([TE-60,TE,TE+60]); P=[]
for t in dt: x=kepler(m,t)+PL(t)[0]-PL(t)[3]; P.append(x/np.linalg.norm(x,axis=1)[:,None])
near={}
for b,(S,f) in [*OR.items(),('20th',(None,F8))]: u,_=sky(f['y'][None],f['t0'],dt,PL(dt)[:,3]); d=np.degrees(np.max([np.linalg.norm(P[k]-u[k],axis=1) for k in range(3)],0)); j=d.argmin(); near[b]=(d[j],m.name.values[j])
claim(near['Q'][1]=='2026 RW35' and near['Q'][0]<.05,f"Q is {near['Q'][1]} (found from the ground in 2026): {3600*near['Q'][0]:.0f} arcsec on all three dates, so the method finds known bodies"); o={b:v for b,v in near.items() if b not in 'BQ'}; j=min(o,key=lambda b:o[b][0]); claim(len(o)==20 and o[j][0]>.3,f'{len(o)} bodies are not in the orbit file of today: nearest named object {o[j][0]:.2f} deg away ({j}, {o[j][1]})')
if o[j][0]<=.3: print('      a body closer than 0.3 deg has probably been catalogued since 29 December 2026:',{b:v for b,v in o.items() if v[0]<.3})
r=requests.get('https://data.minorplanetcenter.net/api/get-obs',json=dict(desigs=['2010 MQ75'],output_format=['OBS_DF']),timeout=120).json()[0]['OBS_DF']; L=[l for x in r for l in str(x['obs80']).split('\n') if len(l)>=80]; W=[]
for a,b in zip(L[:-1],L[1:]):
    if a[14]=='S' and b[14]=='s': d=float(a[23:32]); t=(pd.Timestamp(int(a[15:19]),int(a[20:22]),1)-pd.Timestamp('2010-01-01')).days+d-1+66.184/86400; W.append((t,15*(float(a[32:34])+float(a[35:37])/60+float(a[38:44])/3600),(-1 if a[44]=='-' else 1)*(float(a[45:47])+float(a[48:50])/60+float(a[51:56])/3600),*[float(b[i]+b[i+1:i+11].strip())/(AU if b[32]=='1' else 1) for i in (34,46,58)]))
W=np.array(W); f=OR['B'][1]; u,_=sky(f['y'][None],f['t0'],W[:,0],PL(W[:,0])[:,3]+W[:,3:]); d=np.linalg.norm(u[:,0]-uv(W[:,1],W[:,2]),axis=1)*AS; claim(len(W)>=15 and d.max()<4,f'B is 2010 MQ75 (WISE, two days in June 2010): {len(W)} WISE positions, none more than {d.max():.1f} arcsec from the orbit of B')
# ---------------------------------------------------------------- 4. 2027 and the census
print('4. Places in 2027 and the census'); E=pd.read_csv(os.path.join(H,'data/ephemeris_2027.csv')); w=0; er=0; ed=0; BE={}
for b,g in E.groupby('body'): t=((pd.to_datetime(g.date)-pd.Timestamp('2010-01-01')).dt.days).values*1.; S,f=OR[b]; D,_=sky(np.vstack([f['y'],f['y']+np.diag(ST)]),f['t0'],t,PL(t)[:,3]); w=max(w,(np.linalg.norm(D[:,0]-uv(g.ra.values,g.dec.values),axis=1)*AS).max()); J=D[:,1:]-D[:,:1]; v=np.sqrt(np.einsum('njk,jl,nlk->n',J,f['C'],J))*AS; er=max(er,v.max()); BE[b]=v[g.good.values.astype(bool)].max(); ed=max(ed,abs(np.hypot(g.err_major_arcsec,g.err_minor_arcsec)/v-1).max())
claim(len(BE)==19 and max(BE.values())<14.5 and BE['I']<1 and BE['J']<1,f"errors on the good dates of 2027: {min(BE.values()):.1f} to {max(BE.values()):.1f} arcsec; I {BE['I']:.1f}, J {BE['J']:.1f}"); claim(w<3,f'places of 2027 repeated within {w:.1f} arcsec'); claim(er<60 and ed<.2,f'largest formal error of any of the 19 bodies on any date of 2027: {er:.0f} arcsec; error ellipses of the table repeated within {100*ed:.0f} percent')
k=pd.read_csv(os.path.join(H,'data/tracks.csv')); tap=lambda n,q:pd.read_csv(cached(n,'https://gea.esac.esa.int/tap-server/tap/sync',call=requests.post,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))); A=tap('alerts.csv','select alert_id,transit_id from gaiadr4.sso_alerts').merge(tap('transits.csv','select source_id,transit_id from gaiadr4.sso_observation where source_id in ('+','.join(map(str,k.source_id))+')'),on='transit_id'); al=set(A.source_id)&set(k[k.counts_as_unknown].source_id); claim(len(al)==7,f'{len(al)} of these unknown runs had been announced as alerts by Gaia itself'); u=k[k.counts_as_unknown]; claim(len(u)==52 and (u.dec<-30).sum()==33,f'{len(u)} Gaia runs of unknown bodies, {(u.dec<-30).sum()} of them south of declination -30'); x=m.a*(1-m.e); x=np.maximum(x,1.02); x=m.H+5*np.log10(x*np.sqrt(x*x-1)); mb=(m.a*(1-m.e)>1.666)&m.a.between(2,3.6)&(x<20.25); yr=pd.to_numeric(m.name.str.extract(r'(\d{4}) [A-Z]{2}')[0],errors='coerce'); n25=int((mb&(yr>=2025)).sum())
claim(365000<mb.sum()<390000,f'main belt asteroids that reach magnitude 20.25 at quadrature at perihelion: {mb.sum()} known'); claim(200<u.weight_x2025.sum()<250,f'missing among them, sum of the weights: {u.weight_x2025.sum():.0f} (published median 204, 107 to 399)'); z=k[k.named_2025_or_later.astype(bool)]; claim(90<n25<250 and 90<z.weight_x2025.sum()<140,f'control, objects named in 2025 and 2026: sum {z.weight_x2025.sum():.0f}, true number {n25} (the weights themselves are not derived again here)')
print('all claims reproduced' if not bad else f'{len(bad)} CLAIMS FAILED'); sys.exit(len(bad)>0)
