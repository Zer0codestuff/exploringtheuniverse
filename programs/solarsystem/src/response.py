"""Linear response of an orbit to the correction of the ATLAS positions. Independent of the main pipeline: MPC observations, JPL state (Horizons), Sun, planets and Moon (DE440), finite differences.
response.py a2 | neo | 3i"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,json,os,re,time,warnings; warnings.filterwarnings('ignore'); from scipy.integrate import solve_ivp; from fetchneo import get,fn,D; import ephem as E; 
AT=('T05','T08','M22','W68','R17'); AS=206264.806; _T=None; C=E.C_AUD; GM=np.r_[E.GMP['sun'],[E.GMP[p] for p in E.PL]]*86400**2/E.AU**3
def table():
    """Sun, planets, Moon on a 0.25 d grid, barycentric au, TDB days since 2010-01-01; positions and velocities for Hermite interpolation"""
    global _T
    f=D+'plan2.npz'
    if _T is None:
        if not os.path.exists(f):
            t=np.arange(-23800,43200,.25); e=E.Eph(ast=False); td=E.tcb2tdb(t); s,p=e.planets(t); np.savez(f,t=td,x=np.concatenate([s[None],p]).transpose(2,0,1)/E.K)
        z=np.load(f); x=z['x']; t=z['t']; v=np.gradient(x,t[1]-t[0],axis=0); v[2:-2]=(x[:-4]-8*x[1:-3]+8*x[3:-1]-x[4:])/12/(t[1]-t[0]); _T=(t[0],t[1]-t[0],x,v)
    return _T
def planets(t):
    t0,h,x,v=table(); k=int((t-t0)/h); u=(t-t0)/h-k; a,b,c,d=(1+2*u)*(1-u)**2,u*(1-u)**2*h,u*u*(3-2*u),u*u*(u-1)*h; return a*x[k]+b*v[k]+c*x[k+1]+d*v[k+1]
def rhs(t,y,ng):
    Y=y.reshape(-1,6); P=planets(t); d=P[:,None]-Y[None,:,:3]; r2=(d**2).sum(2); a=(GM[:,None,None]*d/(r2**1.5)[:,:,None]).sum(0); s=-d[0]; r=np.sqrt(r2[0]); rh=s/r[:,None]; v=Y[:,3:]-_T[3][int((t-_T[0])/_T[1]),0]
    g=GM[0]/C**2/r[:,None]**3; a+=g*((4*GM[0]/r[:,None]-(v**2).sum(1)[:,None])*s+4*(s*v).sum(1)[:,None]*v)
    if ng.any(): h=np.cross(s,v); h/=np.linalg.norm(h,axis=1)[:,None]; T=np.cross(h,rh); a+=(ng[:,:1]*rh+ng[:,1:2]*T+ng[:,2:3]*h)/r[:,None]**2
    return np.c_[Y[:,3:],a].ravel()
def prop(t0,Y,ng,ts):
    """Y (m,6) at t0 -> (len(ts),m,6)"""
    o=np.zeros((len(ts),)+Y.shape)
    for q,te in ((ts>=t0,ts.max()),(ts<t0,ts.min())):
        if not q.any(): continue
        i=np.flatnonzero(q); i=i[np.argsort(np.abs(ts[i]-t0))]; te=ts[i[-1]]
        if abs(te-t0)<1e-9: o[i]=Y; continue
        s=solve_ivp(rhs,(t0,te),Y.ravel(),method='DOP853',rtol=1e-11,atol=1e-14,args=(ng,),t_eval=ts[i],max_step=20.)
        if s.y.shape[1]!=len(i): raise RuntimeError('integration')
        o[i]=s.y.T.reshape(len(i),*Y.shape)
    return o
LEAP=[(2017,37),(2015.5,36),(2012.5,35),(2009,34),(2006,33),(1999,32),(1997.5,31),(1996,30),(1900,29)]
def jdays(y,m,d): a=(14-m)//12; yy=y+4800-a; mm=m+12*a-3; return int(d)+(153*mm+2)//5+365*yy+yy//4-yy//100+yy//400-32045-.5-2455197.5+(d-int(d))
def parse(txt):
    """rows: t (TDB days since 2010.0), ra, dec (rad), station, catalogue, kind; ground optical and Gaia (258) positions"""
    R=[]; radar=0
    for l in txt.split('\n'):
        if len(l)<80: continue
        k=l[14]
        if k in 'Rr': radar+=1; continue
        if k in 'svV' or (k=='S' and l[77:80]!='258') or k in 'xX' : continue
        try:
            y,m,d=int(l[15:19]),int(l[20:22]),float(l[23:32]); ra=(float(l[32:34])+float(l[35:37])/60+float(l[38:44] or 0)/3600)*15; de=(float(l[45:47])+float(l[48:50])/60+float(l[51:56] or 0)/3600)*(-1 if l[44]=='-' else 1); t=jdays(y,m,d); ls=next(b for a,b in LEAP if y+(m-1)/12>=a); R.append((t+(ls+32.184)/86400,np.radians(ra),np.radians(de),l[77:80],l[71],k))
        except (ValueError,StopIteration): continue
    return R,radar
def sigmas(R,at):
    """Veres et al. 2017 weights (arcsec), more than four positions per night share the weight; `at` is the value for ATLAS"""
    V={'F51':.2,'F52':.2,'G96':.5,'703':.8,'691':.5,'644':.4,'E12':.75,'608':.6,'G45':.6,'D29':.75,'699':.8,'W84':.5,'T09':.1,'568':.15,'T12':.1,'T14':.1,'258':.003,**{s:at for s in AT}}; st=np.array([r[3] for r in R]); s=np.array([V.get(r[3],1. if r[4]!=' ' else 1.5)*(10 if r[5] in 'PAN' and r[0]<-5500 else 1) for r in R]); n=np.floor(np.array([r[0] for r in R])); _,g,c=np.unique(np.array([f'{a}{int(b)}' for a,b in zip(st,n)]),return_inverse=True,return_counts=True); return s*np.sqrt(np.maximum(1,c[g]/4.)),st
def state(des,t0):
    f=f'{D}hz/{fn(des)}_{t0:.0f}.txt'
    if not os.path.exists(f):
        cmd="'DES=C/2025 N1;'" if des=='3I' else (f"'{des};'" if des.isdigit() else f"'DES={des};'"); r=get('https://ssd.jpl.nasa.gov/api/horizons.api',params=dict(format='text',COMMAND=cmd,OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='VECTORS',CENTER="'@0'",TLIST=f"'{t0+2455197.5}'",REF_PLANE='FRAME',OUT_UNITS='AU-D',VEC_TABLE='2')); time.sleep(.3); open(f,'w').write(r.text if r else '')
    t=open(f).read()
    if '$$SOE' not in t: return None
    v=[float(a) for a in re.findall(r'=\s*(-?\d\.\d+E[+-]\d+)',t[t.index('$$SOE'):t.index('$$EOE')])]; return np.array(v[:6])
_P=None
def topo(st,t):
    """station from the geocentre, au in J2000 axes, with precession and nutation"""
    global _P
    if _P is None:
        _P={}
        for l in open('data/solarsystem/cat/ObsCodes.html'):
            try: _P[l[:3]]=(np.radians(float(l[4:13])),float(l[13:21]),float(l[21:30]))
            except ValueError: pass
    import erfa
    p=np.array([_P.get(s,(0,0,0)) for s in st]); tt=55197+np.asarray(t); u1=tt-69.2/86400; th=erfa.gst06a(2400000.5,u1,2400000.5,tt)+p[:,0]; x=np.c_[p[:,1]*np.cos(th),p[:,1]*np.sin(th),p[:,2]]; return np.einsum('nji,nj->ni',erfa.pnm06a(2400000.5,tt),x)*6378.137/E.AU
def bias(R,st):
    """position error by the recipe (arcsec) and flag of the affected positions"""
    from recipe import offset,cd
    n=np.array([cd(s) if s.isalnum() and s.upper()==s else -1 for s in st]); o=offset(n,np.array([ord(r[4]) for r in R]),2010+np.array([r[0] for r in R])/365.25,np.array([r[1] for r in R]),np.array([r[2] for r in R])); return o,(o!=0).any(1)
def design(des,R,npar=6,ng0=np.zeros(3)):
    """derivatives of RA cos Dec and Dec (arcsec) with respect to state (1e-7 au, 1e-9 au/d) and A2 (1e-13) or A1, A2, A3; returns A (n,2,npar), t0, y0, distance"""
    t=np.array([r[0] for r in R]); t0=np.round(np.median(t)); y=state(des,t0)
    if y is None: return None
    S=np.r_[np.full(3,1e-7),np.full(3,1e-9)]; m=npar+1; Y=np.tile(y,(m,1)); ng=np.tile(ng0,(m,1)).astype(float); Y[np.arange(1,7),np.arange(6)]+=S
    if npar==7: ng[7,1]+=1e-13
    if npar==9: ng[[7,8,9],[0,1,2]]+=1e-10
    tu,iu=np.unique(t,return_inverse=True); inv=np.arange(len(t)); ts=t; X=prop(t0,Y,ng,tu)[iu]; ea=np.array([planets(a)[3] for a in ts])+topo([r_[3] for r_ in R],ts); d=X[:,:,:3]-ea[:,None]; r=np.linalg.norm(d,axis=2); d-=(r/C)[:,:,None]*X[:,:,3:]; ra=np.arctan2(d[:,:,1],d[:,:,0]); de=np.arcsin(d[:,:,2]/np.linalg.norm(d,axis=2)); w=lambda a:(a+np.pi)%(2*np.pi)-np.pi
    A=np.stack([w(ra[:,1:]-ra[:,:1])*np.cos(de[:,:1]),de[:,1:]-de[:,:1]],1)*AS; o=np.array([[r_[1],r_[2]] for r_ in R]); res=np.c_[w(o[:,0]-ra[inv,0])*np.cos(o[:,1]),o[:,1]-de[inv,0]]*AS; return A[inv],t0,Y,ng,res,r[inv,0]
def normal(A,s,res=None):
    """covariance in scaled parameters; positions further than 4 sigma (at least 2 arcsec) from the JPL orbit get no weight"""
    w=1/s**2
    if res is not None: w=np.where((np.abs(res)<np.maximum(4*s,2.)[:,None]).all(1),w,0)
    B=A.reshape(-1,A.shape[2]); W=np.repeat(w,2); N=(B*W[:,None]).T@B; d=np.sqrt(np.diag(N)); d[d==0]=1; return np.linalg.pinv(N/np.outer(d,d),rcond=1e-15,hermitian=True)/np.outer(d,d),B,W
def shift(A,s,b,res=None):
    """stable version: orbit change dx when b is taken off the positions, its covariance C, size S in sigma over all parameters, and size along the worst known direction"""
    w=1/s**2
    if res is not None: w=np.where((np.abs(res)<np.maximum(4*s,2.)[:,None]).all(1),w,0)
    W=np.sqrt(np.repeat(w,2)); B=A.reshape(-1,A.shape[2])*W[:,None]; d=np.sqrt((B**2).sum(0)); d[d==0]=1; U,sv,Vt=np.linalg.svd(B/d,full_matrices=False); y=U.T@(-W*b.ravel()); dx=(Vt.T@(y/sv))/d; Q=(Vt.T/sv)/d[:,None]; return dx,Q@Q.T,float(np.linalg.norm(y)),float(abs(y[-1])),Q,W**2
