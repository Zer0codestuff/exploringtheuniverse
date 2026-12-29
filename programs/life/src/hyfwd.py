"""Goal 1, step 2: transmission spectra with the recipe of Binet et al. 2026 (arXiv:2609.05264, table 10), itself the recipe of the K2-18 b papers:
one temperature, H2 and He as filler (He/H2 = 0.17), constant mass fractions, grey cloud top Pc over a fraction phi of the limb, reference pressure free, collisions of H2 and He.
The reference pressure only shifts the spectrum, so it is integrated by hand (hyev.py). bank() returns model spectra for random draws from the prior."""
import numpy as np,os,sys
O="data/life/jw/op/"; RE,ME,RS,G,kB,mH=6.371e8,5.972e27,6.957e10,6.674e-8,1.380649e-16,1.6605e-24
# radius, mass (Earth), stellar radius (Sun), T equilibrium: table 1 of Binet et al.; prior of T; baseline gases; upper and lower limits of log10 mass fraction
P={"K2-18 b":(2.56,8.63,.44,280,(0,600),{"CH4":(-11,0),"CO2":(-11,0)},(-11,0)),"TOI-732 c":(2.41,8.04,.38,360,(0,600),{"CH4":(-11,0),"CO2":(-11,0),"H2O":(-11,0),"CO":(-11,0)},(-11,0)),
 "TOI-270 d":(2.19,4.78,.38,390,(0,600),{"CH4":(-11,0),"CO2":(-11,0),"H2O":(-11,0)},(-11,0)),"GJ 1214 b":(2.73,8.41,.22,570,(200,1500),{"CO2":(-3,0)},(-11,-1)),"WASP-107 b":(9.70,30.5,.66,750,(200,1500),{"SO2":(-11,-1),"H2O":(-11,-1),"H2S":(-11,-1),"PH3":(-11,-1),"SO":(-11,-1)},(-11,-1)),
 "L 168-9 b":(1.39,4.07,.60,960,(200,1500),{"CO2":(-3,0)},(-11,-1)),"WASP-39 b":(14.3,89.3,.93,1150,(500,3000),{"H2O":(-11,0)},(-11,0)),"GJ 367 b":(.68,.63,.46,1360,(500,3000),{"CO2":(-3,0)},(-11,-1)),
 "WASP-43 b":(11.3,652.,.66,1400,(500,3000),{"H2O":(-11,0)},(-11,0)),"HAT-P-12 b":(10.749,67.06,.701,963,(200,1500),{"H2O":(-11,0)},(-11,0)),"WASP-17 b":(20.8,154.,1.58,1750,(500,3000),{"H2O":(-11,0)},(-11,0))}
M_=dict(H2O=18.015,CO2=44.01,CH4=16.043,CO=28.01,NH3=17.03,H2S=34.08,SO2=64.06,PH3=34.0,HCN=27.03,C2H2=26.04,C2H4=28.05,CS=44.08,OCS=60.08,SO=48.06,CH3Cl=50.49,CH3F=34.03,SO3=80.06,H2CO=30.03,SiO=44.08,N2O=44.01,HNO3=63.01,H2O2=34.01,CS2=76.14,SiH4=32.12,H2CS=46.09,O3=48.0,HCl=36.46,DMS=62.13,DMDS=94.2,CH3SH=48.11,C2H6=30.07,CH3OH=32.04,CH3Br=94.94,CH3I=141.94,CH3CN=41.05,HCOOH=46.03,COF2=66.01,HOCl=52.46,NO2=46.01,NO=30.01,ClONO2=97.46,HO2=33.0,CF4=88.0,NF3=71.0,SF6=146.06,GeH4=76.6,C2N2=52.04,COCl2=98.92,C4H2=50.06,HC3N=51.05,C3H4=40.06,C3H8=44.1,CH3=15.03,HOBr=96.91,AsH3=77.95)
NL=30; LP=np.linspace(np.log(1e-7),np.log(10.),NL)      # ln pressure in bar
def points(lo,hi,nu,k=80):
    "k sample points in every bin, evenly spaced in the table (nu ascending)"
    o=[]
    for a,b in zip(lo,hi):
        i=np.searchsorted(nu,1e4/b); j=max(np.searchsorted(nu,1e4/a),i+1); o.append(np.unique(np.linspace(i,j-1,min(k,j-i)).round().astype(int)))
    n=max(map(len,o)); I=np.array([np.r_[q,np.full(n-len(q),-1)] for q in o]); return I
_c={}
def gas(g):
    if g not in _c:
        if "~" in g: _c[g]=ghost(*g.split("~"))
        else: z=np.load(O+g+".npz"); _c[g]=(z["T"].astype(float),z["P"].astype(float),z["nu"].astype(float),z["x"])
    return _c[g]
def ghost(g,how):
    """a gas that does not exist: the measured spectrum of g moved by how cm-1 inside 780 to 2100 cm-1 (what leaves on one side comes back on the other), "m" = mirrored first"""
    T,Pg,nu,x=gas(g); a,b=np.searchsorted(nu,[780.,2100.]); f=nu[a:b]; y=x[...,a:b]; h=how.replace("m",""); v=f-float(h or 0); v=780+(v-780)%1320
    if "m" in how: v=2880-v
    k=np.clip(np.searchsorted(f,v),0,len(f)-1); z=x.copy(); z[...,a:b]=y[...,k]; return T,Pg,nu,z
def cia(nu):
    sys.path.insert(0,"data/life/jw/py"); import h5py; f=h5py.File("data/life/jw/xsc/Opacity_database_cia.hdf5","r"); T=np.array([100,200,300,400,600,900,1200,1700,2300.]); o=[]
    for k in("H2-H2","H2-He"):
        t=f[k]["T"][:]; n=f[k]["nu"][:]; a=f[k]["log(cia)"]; o.append([np.interp(nu,n,a[int(abs(t-x).argmin())],right=-90,left=-90)+10 for x in T])
    return T,np.array(o)       # table in m5 -> log10 cm5 per molecule2
def lib():
    import ctypes,subprocess; h="programs/life/src/hyfwd.c"; o="data/life/jw/hyfwd.so"
    if not os.path.exists(o) or os.path.getmtime(o)<os.path.getmtime(h): t=o+str(os.getpid()); subprocess.run(["gcc","-O3","-march=native","-ffast-math","-shared","-fPIC","-o",t,h,"-lm"],check=True); os.replace(t,o)
    return ctypes.CDLL(os.path.abspath(o)).run
_r=None
def run(iT,X,mu,xh2,xhe,H,L,TT,PG,S,C,ptr,PcI,phi,Rf,out):
    global _r
    from ctypes import c_int,c_void_p
    if _r is None: _r=lib(); _r.restype=None
    f=lambda a,t:np.ascontiguousarray(a,t); A=[f(iT,np.int32),f(X,float),f(xh2,float),f(xhe,float),f(H,float),f(L,float),f(TT,float),f(PG,float),f(S,np.float32),f(C,float)]; B=[f(ptr,np.int32),f(LP,float),f(PcI,float),f(phi,float),f(Rf,np.float32)]; v=lambda a:a.ctypes.data_as(c_void_p); nT,ng,nP,nn=S.shape
    _r(*map(c_int,(len(iT),ng,nP,nn,len(ptr)-1,NL,PcI.shape[1])),*map(v,A),c_int(nT),*map(v,B),v(out))
def tint(TG,x,TT):
    "interpolate a log table [..,T,point] to the temperatures TT, linear in 1/T, no extrapolation"
    i=np.clip(np.searchsorted(TG,TT)-1,0,len(TG)-2); f=np.clip((1/TT-1/TG[i])/(1/TG[i+1]-1/TG[i]),0,1)[:,None]; return x[...,i,:]*(1-f)+x[...,i+1,:]*f
NT=48
def temps(pl): t=P[pl][4]; e=np.linspace(max(t[0],40),t[1],NT+1); return (e[1:]+e[:-1])/2
def setup(gases,lo,hi,TT,k=80):
    nu=gas("CO2")[2]; I=points(lo,hi,nu,k); idx=np.concatenate([q[q>=0] for q in I]); ptr=np.r_[0,np.cumsum([(q>=0).sum() for q in I])]; S=[]
    for g in gases: T,Pg,n,x=gas(g); assert len(n)==len(nu); S.append(10**tint(T,x[:,:,idx].astype(float),TT))          # [P,T,point]
    CT,C=cia(nu[idx]); w=1e4/nu[idx]; return dict(TT=TT,PG=gas("CO2")[1],S=np.array(S).transpose(2,0,1,3).astype(np.float32),C=np.array([10**tint(CT,c,TT) for c in C]),ptr=ptr,Rf=(8.14e-29/w**4).astype(np.float32))
def draws(pl,n,seed,extra=None,K=8):
    "prior draws; the common parameters are identical with and without the extra gas"
    R,M,Rs,Te,tp,base,xl=P[pl]; r=np.random.default_rng(seed); g=list(base); Tq=r.permutation(np.arange(n)%NT); X=np.array([r.uniform(*base[a],n) for a in g]+[r.uniform(*xl,n)]).T; Pc=r.uniform(np.log(1e-6),np.log(10.),(n,K)); ph=r.uniform(0,1,(n,K))
    return (g+[extra],Tq,X,Pc,ph) if extra else (g,Tq,X[:,:-1],Pc,ph)
def spectra(pl,gases,T,lX,Pc,ph,lo,hi,k=80,su=None):
    R,M,Rs=P[pl][:3]; TT=temps(pl); su=su or setup(gases,lo,hi,TT,k); X=10.**lX; s=X.sum(1); ok=s<1; f=np.clip(1-s,0,1); mf=np.array([M_[g.split("~")[0]] for g in gases]); h2=2.016; he=4.0026*.17; nh=f/(h2+he); mu=1/((X/mf).sum(1)+nh*(1+.17)); q=X/mf*mu[:,None]; xh2=nh*mu; xhe=.17*xh2
    g=G*M*ME/(R*RE)**2; H=kB*TT[T]/(mu*mH*g); L=np.sqrt(2*np.pi*R*RE*H); out=np.empty((len(T),Pc.shape[1],len(lo)))
    run(T,q,mu,xh2,xhe,H,L,TT,su["PG"],su["S"],su["C"],su["ptr"],Pc,ph,su["Rf"],out)
    c=2*R*RE/(Rs*RS)**2*1e6; return out*c,ok,H*c      # ppm; height above 10 bar; scale height in ppm
