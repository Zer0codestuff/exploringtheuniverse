"""Light bending by Jupiter and Saturn from Gaia DR4 epoch astrometry. Everything is downloaded again: raw epochs (ESA bulk files, only the needed columns, about 15 GB, nothing kept) and planet, Gaia positions (JPL Horizons).
Independent rewrite of the research code. Usage: verify.py [processes]   needs about 6 GB of memory and 12 to 20 minutes."""
import sys,os,io,time,threading,multiprocessing as mp,numpy as np,pandas as pd,requests,pyarrow.parquet as pq
from scipy.interpolate import CubicSpline
H=os.path.dirname(os.path.abspath(__file__));CDN='https://cdn.gea.esac.esa.int/';AU=1.495978707e11;c0=299792458.;AS=np.degrees(3600);DAY=86400.;LT=AU/c0
GM=dict(jupiter=1.26686531e17,saturn=3.7931207e16);J2=dict(jupiter=(.014736,7.1492e7),saturn=(.016291,6.033e7));POLE=dict(jupiter=(268.057,64.495),saturn=(40.589,83.537))
COL=['source_id','transit_id','ra0','dec0','obs_time_bary_corr','parallax_factor_al','parallax_factor_ac','centroid_pos_al','centroid_pos_error_al','ccd_proc_flags','transit_proc_flags','g_mag']
# ---------------------------------------------------------------- downloads
def rng(url,a,b):
    for k in range(8):
        try:
            r=requests.get(url,headers={'Range':f'bytes={a}-{b-1}'},timeout=(20,180))
            if r.status_code==206 and len(r.content)==b-a:return r.content
        except requests.RequestException:pass
        time.sleep(min(60,2*2**k))
    raise IOError(url)
class Holes(io.RawIOBase):
    """file object that only knows the byte ranges put into it"""
    def __init__(s,size):s.size,s.seg,s.p=size,[],0
    def readable(s):return True
    def seekable(s):return True
    def tell(s):return s.p
    def seek(s,o,w=0):s.p=o if w==0 else s.p+o if w==1 else s.size+o;return s.p
    def read(s,n=-1):
        a=s.p;b=s.size if n<0 else min(a+n,s.size)
        for x,d in s.seg:
            if x<=a and b<=x+len(d):s.p=b;return d[a-x:b-x]
        raise IOError('not loaded')
def columns(key,size,cols):
    u=CDN+key;t=rng(u,size-(1<<17),size);n=int.from_bytes(t[-8:-4],'little')+8
    if n>len(t):t=rng(u,size-n,size)
    f=Holes(size);f.seg.append((size-len(t),t));p=pq.ParquetFile(f);m=p.metadata;r=[]
    for g in range(m.num_row_groups):
        for c in range(m.num_columns):
            x=m.row_group(g).column(c)
            if x.path_in_schema.split('.')[0] in cols:a=x.dictionary_page_offset or x.data_page_offset;a=min(a,x.data_page_offset);r.append([a,a+x.total_compressed_size])
    r.sort();q=[r[0]]
    for a,b in r[1:]:
        if a-q[-1][1]<1<<18:q[-1][1]=max(b,q[-1][1])
        else:q.append([a,b])
    for a,b in q:f.seg.append((a,rng(u,a,b)))
    return pq.ParquetFile(f).read(columns=cols,use_threads=False)
def horizons(code):
    o=[]
    for a,b in(('2014-07-20','2017-01-01'),('2017-01-01','2020-01-26')):
        for k in range(6):
            r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=f"'{code}'",OBJ_DATA="'NO'",MAKE_EPHEM="'YES'",EPHEM_TYPE="'VECTORS'",CENTER="'500@0'",START_TIME=f"'{a}'",STOP_TIME=f"'{b}'",STEP_SIZE="'6h'",OUT_UNITS="'AU-D'",REF_PLANE="'FRAME'",VEC_TABLE="'2'",CSV_FORMAT="'YES'"),timeout=300).text
            if '$$SOE' in r:break
            time.sleep(10*(k+1))
        for l in r.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines():f=l.split(',');o.append([float(f[0])]+[float(x) for x in f[2:5]])
    o=np.array(o);o=o[np.unique(o[:,0],return_index=True)[1]];return o
# ---------------------------------------------------------------- geometry
def unit(ra,de):a,d=np.radians(ra),np.radians(de);return np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],-1)
def frame(p):r=np.hypot(p[...,0],p[...,1]);z=0*r;return np.stack([-p[...,1]/r,p[...,0]/r,z],-1),np.stack([-p[...,2]*p[...,0]/r,-p[...,2]*p[...,1]/r,r],-1)
def tdb(tcb):
    """TCB seconds since J2010.0 to TDB Julian day"""
    x=tcb/DAY+2455197.5;return x-1.550519768e-8*(x-2443144.5003725)
class Sky:
    def __init__(s,E):
        s.gaia=CubicSpline(E['gaia'][:,0],E['gaia'][:,1:]);s.b={};s.v={};jd=E['gaia'][8:-8,0]
        for n in('jupiter','saturn'):
            S=CubicSpline(E[n][:,0],E[n][:,1:]);g=s.gaia(jd);p=S(jd)-g
            for _ in range(4):p=S(jd-np.linalg.norm(p,axis=1)*LT/DAY)-g    # where the planet was when the light passed it
            s.b[n]=CubicSpline(jd,p);s.v[n]=S.derivative()
def patterns(n,p,jd,star,th,vel):
    """along-scan deflection [mas] in general relativity: main term, flattening term, change of the main term if the lens stood at the instantaneous position; along, across, total distance [arcsec]"""
    r=np.linalg.norm(p,axis=-1);u=p/r[...,None];e,q=frame(u);k=(star*u).sum(-1);x,y=(star*e).sum(-1)/k,(star*q).sum(-1)/k;b=np.hypot(x,y);s,c=np.sin(th),np.cos(th);D=4*GM[n]/c0**2/(r*AU)*AS*1e3
    j,R=J2[n];w=unit(*POLE[n]);Z=D*np.conj(-j*(R/(r*AU))**2*((w*e).sum(-1)+1j*(w*q).sum(-1))**2/(x+1j*y)**3)
    d=vel*(r*LT/DAY)[...,None];sx,sy=(d*e).sum(-1)/r,(d*q).sum(-1)/r;f=lambda X,Y:D*(X*s+Y*c)/(X*X+Y*Y);h=1e-7
    return D/b**2*(x*s+y*c)*(1+np.cos(b))/2,Z.real*s+Z.imag*c,(f(x-h*sx,y-h*sy)-f(x+h*sx,y+h*sy))/(2*h),(x*s+y*c)*AS,(x*c-y*s)*AS,b*AS
# ---------------------------------------------------------------- one file: normal points, five-parameter fits without the planet transits
def normal(w,e,fl):
    pad=lambda a,fill:(lambda o,v:np.where((i:=o[:-1,None]+np.arange(1,10))<o[1:,None],v[np.minimum(i,len(v)-1)],fill))(a.offsets.to_numpy(),a.values.to_numpy(zero_copy_only=False).astype(float))
    W,E,F=pad(w,np.nan),pad(e,np.nan),pad(fl,0).astype(np.int64);ok=np.isfinite(W)&(E>0)&(abs(W)<1e5)&((F&1056)==0)&np.isin(F&15,(0,4,9));W=np.where(ok,W,np.nan);use=ok.sum(1)>=3
    m=np.full(len(W),np.nan);mad=m.copy();m[use]=np.nanmedian(W[use],1);mad[use]=1.4826*np.nanmedian(abs(W[use]-m[use,None]),1);k=ok&(abs(W-m[:,None])<4*np.maximum(mad[:,None],E));P=np.where(k,1/E**2,0);s=P.sum(1);use&=k.sum(1)>=3
    with np.errstate(all='ignore'):y=np.where(use,m+np.where(k,P*(W-m[:,None]),0).sum(1)/s,np.nan);return y,1/np.sqrt(s),np.where(k,P*(W-y[:,None])**2,0).sum(1)/np.maximum(k.sum(1)-1,1)
def one(a):
    key,size,ctrl=a
    try:
        T=columns(key,size,COL);g=lambda c:T[c].combine_chunks();f=lambda c:g(c).to_numpy(zero_copy_only=False).astype(float);sid=g('source_id').to_numpy();tid=g('transit_id').to_numpy()
        obmt=204800.*((tid>>17)&0x3FFFFFFFFFF);tc=CLOCK(obmt);jd=tdb(tc);star=unit(f('ra0'),f('dec0'));near=np.zeros(len(sid),np.int8);sep={}
        for i,n in enumerate(('jupiter','saturn')):p=SKY.b[n](jd);p/=np.linalg.norm(p,axis=1)[:,None];near[np.linalg.norm(p-star,axis=1)<2*np.sin(np.radians(.5))]=i+1
        s0,inv=np.unique(sid,return_inverse=True);hit=np.bincount(inv,near>0)>0;k=hit[inv]
        if not k.any():return None
        w,sg,cc=normal(*[g(c).filter(__import__('pyarrow').array(k)) for c in('centroid_pos_al','centroid_pos_error_al','ccd_proc_flags')]);z={c:f(c)[k] for c in('ra0','dec0','obs_time_bary_corr','parallax_factor_al','parallax_factor_ac','g_mag')};fl=f('transit_proc_flags')[k].astype(np.int64)
        sid,tid,obmt,tc,jd,star,near=[v[k] for v in(sid,tid,obmt,tc,jd,star,near)];k=np.isfinite(w)&((fl>>15&1)==0);w,sg,cc,sid,tid,obmt,tc,jd,star,near,fl=[v[k] for v in(w,sg,cc,sid,tid,obmt,tc,jd,star,near,fl)];z={c:v[k] for c,v in z.items()}
        e,q=frame(star);P=SKY.gaia(jd);pE,pN=-(P*e).sum(1),-(P*q).sum(1);th=np.arctan2(pE,pN)+np.arctan2(z['parallax_factor_ac'],z['parallax_factor_al']);t=(tc+(P*star).sum(1)*LT)/(365.25*DAY)-7.5
        s,c=np.sin(th),np.cos(th);A=np.stack([s,c,s*t,c*t,s*pE+c*pN],1);v=1/(sg**2+.06**2);u,i=np.unique(sid,return_inverse=True);n=len(u);free=near==0;use=free.copy()
        for it in range(4):
            W=v*use;M=np.stack([np.bincount(i,W*A[:,a]*A[:,b],n) for a in range(5) for b in range(5)],1).reshape(n,5,5);y=np.stack([np.bincount(i,W*A[:,a]*w,n) for a in range(5)],1);N=np.bincount(i,use,n).astype(int);bad=(N<12)|(np.linalg.det(M/np.maximum(np.trace(M,axis1=1,axis2=2),1e-9)[:,None,None])<1e-14);M[bad]=np.eye(5)
            C=np.linalg.inv(M);x=(C@y[...,None])[...,0];r=w-(A*x[i]).sum(1);a=abs(r)*np.sqrt(v);o=np.lexsort((np.where(use,a,np.inf),i));b=np.r_[0,np.cumsum(np.bincount(i,minlength=n))[:-1]];med=a[o][np.minimum(b+np.maximum(N-1,0)//2,len(a)-1)];chi=np.bincount(i,use*r*r*v,n)/np.maximum(N-5,1);h=np.einsum('ij,ijk,ik->i',A,C[i],A);new=free&(a<4.5*np.maximum(1,1.4826*med)[i])
            if (new==use).all():break
            use=new
        good=(~bad&(chi<3))[i];k=good&((near>0)|ctrl);d=pd.DataFrame(dict(sid=sid,ot=obmt/1e9,jd=jd,th=th,r=r,sig=np.sqrt((sg**2+.04**2)*np.clip(chi[i],1,3)+h),g=z['g_mag'],extra=sg*np.sqrt(np.clip(chi[i],1,3)*(np.maximum(cc,1)-1)),fov=(tid>>15&3).astype(np.int8),near=near,x=star[:,0],y=star[:,1],z=star[:,2]))[k];return d
    except Exception as ex:return repr(ex)[:300]+' '+key
def init(E,clk):
    global SKY,CLOCK;SKY=Sky(E);CLOCK=lambda o:np.polyval(clk,(o-1.5e17)/1e17)+o*1e-9
# ---------------------------------------------------------------- joint fit of the shared factors; per passage a 20 s linear spline in time and a slope across
def passage(t,B,r,sig,ac,knot=20.):
    u=(t-t.min())/knot;m=max(int(np.ceil(u.max())),1);u=u*m/max(u.max(),1e-9);N=np.stack([np.clip(1-abs(u-j),0,None) for j in range(m+1)]+[ac/1800],1);w=1/sig**2;k=np.ones(len(t),bool);I=1e-3*np.eye(m+2)
    for _ in range(4):
        W=w*k;z=(r-N@np.linalg.solve((N.T*W)@N+I,(N.T*W)@r))/sig;q=abs(z)<4.5
        if (q==k).all():break
        k=q
    W=w*k;A=(N.T*W)@N+I;K=(N.T*W)@B;return (B.T*W)@B-K.T@np.linalg.solve(A,K),(B.T*W)@r-K.T@np.linalg.solve(A,(N.T*W)@r),r-N@np.linalg.solve(A,(N.T*W)@r)
def absorb(t,fov,G,pat,sig,K,dens=300.):
    """pattern in one telescope, undisturbed stars in the other (dens per square degree): what remains after a cubic spline attitude with nodes every K seconds, fitted CCD by CCD to all of them"""
    from scipy.interpolate import BSpline
    rg=np.random.default_rng(5);y=np.zeros(len(t))
    for a in G:
        if len(a)<40:continue
        u=t[a]-t[a].min();T=u.max();n=rg.poisson(dens*(T+60)/60*.7);tt=np.r_[u,rg.uniform(-30,T+30,n)];p=np.r_[pat[a],np.zeros(n)];w=1/np.r_[sig[a],np.full(n,.09)]**2;kn=np.arange(-30-4*K,T+30+5*K,K)+rg.uniform(0,K);N=len(kn)-4;A=1e-2*np.eye(N);v=np.zeros(N);M=0
        D=lambda x:BSpline.design_matrix(np.clip(x,kn[3],kn[-4]-1e-6),kn,3).toarray()
        for c in(np.arange(9)-4)*4.86:Q=D(tt+c);A+=(Q.T*w)@Q;v+=(Q.T*w)@p;M=M+D(u+c)/9
        y[a]=pat[a]-M@np.linalg.solve(A,v)
    return y
def basis(m,q,l,al,ac,b,g):b=b/60;return np.stack([m,q,l,1/b,1/b**2,-10**(.4*(np.clip(g,10,17)-15))*al/(60*b)/b**2],1)
def total(P):
    M=sum(p[0] for p in P);C=np.linalg.pinv(M);x=C@sum(p[1] for p in P);R=np.stack([p[1]-p[0]@x for p in P]);return x,np.sqrt(np.diag(C@(R.T@R)@C)),C
def groups(d):return np.split(np.arange(len(d)),np.flatnonzero((np.diff(d.ot)>864)|(np.diff(d.fov)!=0))+1)
if __name__=='__main__':
    t0=time.time();E={n:horizons(c) for n,c in(('gaia','-139479'),('jupiter','599'),('saturn','699'))};F=pd.read_csv(H+'/files.csv');o,y=[],[]
    for r in F.iloc[[len(F)//5,len(F)//2,-3]].itertuples():     # on-board clock against TCB, from the smallest columns that hold both
        T=columns(r.key,r.size if isinstance(r.size,(int,np.integer)) else int(F['size'][r.Index]),['transit_id','obs_time_tcb']);a=T['obs_time_tcb'].combine_chunks();b=a.offsets.to_numpy();n=np.diff(b)>=6;o.append((204800.*((T['transit_id'].to_numpy()>>17)&0x3FFFFFFFFFF))[n]);y.append(a.values.to_numpy(zero_copy_only=False)[b[:-1][n]+5]/1e9)
    o,y=np.concatenate(o),np.concatenate(y);clk=np.polyfit((o-1.5e17)/1e17,y-o*1e-9,3);print(f'clock: rms {np.std(y-o*1e-9-np.polyval(clk,(o-1.5e17)/1e17)):.2f} s',flush=True)
    with mp.get_context('spawn').Pool(int(sys.argv[1]) if len(sys.argv)>1 else 3,initializer=init,initargs=(E,clk),maxtasksperchild=10) as pool:
        D=[]
        for i,d in enumerate(pool.imap_unordered(one,[(a,b,c>0) for a,b,c in zip(F.key,F['size'],F.jupiter)])):
            if isinstance(d,str):raise SystemExit(d)
            if d is not None:D.append(d.astype({c:np.float32 for c in('th','r','sig','g','extra')}))
            if i%20==19:print(f'{i+1} of {len(F)} files, {time.time()-t0:.0f} s',flush=True)
    d=pd.concat(D,ignore_index=True);del D;S=Sky(E);res={}
    for i,n in enumerate(('jupiter','saturn')):
        g=d[d.near==i+1].sort_values(['fov','ot']).reset_index(drop=True);jd=g.jd.values;p=S.b[n](jd);r=np.linalg.norm(p,axis=1);v=S.v[n](jd-r*LT/DAY);m,q,l,al,ac,b=patterns(n,p,jd,g[['x','y','z']].values,g.th.values.astype(float),v);R=np.degrees(J2[n][1]/(r*AU))*3600
        print(f'\n{n.upper()}: {len(g)} star transits within 1 degree; within 100, 30, 10, 2 planet radii: {[int((b<k*R).sum()) for k in(100,30,10,2)]}, closest {(b/R).min():.2f} radii')
        B=basis(m,q,l,al,ac,b,g.g.values);f=(b>45)&(abs(ac)>30);G=groups(g);tt=g.ot.values;y=g.r.values.astype(float);sg=g.sig.values.astype(float);lb=np.log(b/120)
        def go(sel,B):
            P=[]
            for a in G:
                a=a[sel[a]]
                if len(a)>=40:P.append(passage(tt[a],B[a],y[a],sg[a],ac[a])[:2])
            return P
        P=go(f,B);x,e,C=total(P);res[n]=(x,e);print(f'  transits used {f.sum()}, passages {len(P)}\n  LIGHT BENDING / GENERAL RELATIVITY = {1+x[0]:.4f} +- {e[0]:.4f} (statistical)\n  position of the lens (0 = where the planet was when the light passed, 1 = where it is when Gaia sees the star): {x[2]:+.3f} +- {e[2]:.3f}')
        z=total(go(f,B[:,:5]));print(f'  without the term for the pull of scattered light: {1+z[0][0]:.4f} +- {z[1][0]:.4f}; the term itself: {x[5]/e[5]:+.1f} sigma')
        z=total(go(f,np.c_[B,-m*lb]));print(f'  power of the distance: {1+z[0][-1]:.4f} +- {z[1][-1]:.4f}');z=total(go(b>20,B[:,:3]));print(f'  flattening term, all stars beyond 20 arcsec, units of the expected term: formal error {z[2][1,1]**.5:.1f} with strength and position free (not measurable)')
        for nm,k in(('telescope 1',f&(g.fov.values==0)),('telescope 2',f&(g.fov.values==1)),('across > 45 arcsec',f&(abs(ac)>45)),('distance > 90 arcsec',f&(b>90)),('G < 15',f&(g.g.values<15))):z=total(go(k,B));print(f'    {nm:22s} {1+z[0][0]:.4f} +- {z[1][0]:.4f}')
        if n=='jupiter':
            f2=(b>20)&((abs(ac)>30)|((al<0)&(abs(ac)>15)));s0=sg;sg=np.sqrt(sg**2+g.extra.values.astype(float)**2)
            for nm,Q in(('with scattered light terms',B[:,[1,0,3,4,5]]),('without them',B[:,[1,0]])):z=total(go(f2,Q));print(f'  FLATTENING TERM, lens at the retarded place, {nm}: {1+z[0][0]:+.2f} +- {z[2][0,0]**.5:.2f} (1 expected)')
            i=np.flatnonzero(f2&(b<28)&(g.g.values<13));j=i[0];a=next(a for a in G if j in a);a=a[f2[a]];M,V,_=passage(tt[a],(a==j)[:,None].astype(float),y[a],sg[a],ac[a]);v=V[0]/M[0,0];e1=M[0,0]**-.5;pr=m[j]+q[j]
            print(f'  star {g.sid.values[j]} (G {g.g.values[j]:.2f}) at {b[j]/R[j]:.2f} radii: predicted {pr:.3f} mas along the scan, measured / predicted {1+v/pr:.3f} +- {e1/abs(pr):.3f}');sg=s0
            for K in(5,15,30):y0=y;y=.01*absorb(tt,g.fov.values,G,m,sg,K);z=total(go(f,B));y=y0;print(f'  share of an artificial 1% deviation that survives the attitude solution, nodes every {K} s: {z[0][0]/.01:.3f}')
        z=np.full(len(g),np.nan);c=y-B[:,:3]@x[:3]
        for a in G:
            if len(a)>=40:z[a]=passage(tt[a],B[a,:1],c[a],sg[a],ac[a])[2]
        ok=abs(z)<4.5*sg
        for nm,k in(('after the planet, same CCD columns (across < 15 arcsec, 2 to 40 radii behind)',(abs(ac)<15)&(al>2*R)&(al<40*R)),('before the planet, same columns',(abs(ac)<15)&(al<-2*R)&(al>-40*R))):k=k&ok;w=1/sg[k]**2;print(f'  mean shift {nm}: {1e3*(z[k]*w).sum()/w.sum():+.0f} +- {1e3/np.sqrt(w.sum()):.0f} micro-arcsec ({k.sum()} transits)')
    # fake planets: same stars, every other visit, planet put at the place of the real event
    g=d[(d.near==1)];P=[];r=g.groupby((g.jd//4).astype(int)).agg(jd=('jd','median'));c=d[(d.near==0)];X=c[['x','y','z']].values
    for jd in r.jd:
        p=S.b['jupiter'](jd);u=p/np.linalg.norm(p);k=np.flatnonzero(np.linalg.norm(X-u,axis=1)<2*np.sin(np.radians(.5)))
        if len(k)<100:continue
        h=c.iloc[k].sort_values(['fov','ot']);v=S.v['jupiter'](jd);m,q,l,al,ac,b=patterns('jupiter',np.broadcast_to(p,(len(h),3)),jd,h[['x','y','z']].values,h.th.values.astype(float),np.broadcast_to(v,(len(h),3)));B=basis(m,q,l,al,ac,b,h.g.values);f=(b>45)&(abs(ac)>30);T=h.ot.values;Y=h.r.values.astype(float);s=h.sig.values.astype(float)
        for a in groups(h):
            a=a[f[a]]
            if len(a)>=40:P.append(passage(T[a],B[a],Y[a],s[a],ac[a])[:2])
    x,e,C=total(P);print(f'\nFAKE JUPITERS: {len(P)} passages, main term {x[0]:+.4f} +- {e[0]:.4f} (must be 0), scatter / formal error {e[0]/C[0,0]**.5:.2f}')
    a,b=res['jupiter'][0][0],res['saturn'][0][0];print(f'\nTotal error with the systematic part from the research run and the audit (0.0020 and 0.0070): Jupiter {1+a:.4f} +- {np.hypot(res["jupiter"][1][0],.0020):.4f}, Saturn {1+b:.4f} +- {np.hypot(res["saturn"][1][0],.0070):.4f}; gamma from Jupiter {1+2*a:.3f} +- {2*np.hypot(res["jupiter"][1][0],.0020):.3f}');print(f'{time.time()-t0:.0f} s')
