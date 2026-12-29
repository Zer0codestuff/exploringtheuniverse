"""Goal 1, step 1b: cross sections from HITRAN lines (open without login) on the same grid as hyopac.py, for gases that ExoMolOP lacks. Voigt, air width, cut at 25 cm-1."""
import os,sys,numpy as np,hapi
from numba import njit
O="data/life/jw/op/"; B=os.path.abspath("data/life/jw/hit"); os.makedirs(B,exist_ok=True); hapi.db_begin(B)
GAS=dict(C2H6=27,CH3OH=39,HNO3=12,HOCl=21,H2O2=25,COF2=29,HCOOH=32,CH3Br=40,CH3CN=41,CF4=42,C4H2=43,HC3N=44,C2N2=48,COCl2=49,CS2=53,CH3I=54,NF3=55,GeH4=52,NO2=10,O3=3,N2O=4,HOBr=37,SF6=30,ClONO2=35,CH3Cl=24,CH3F=51,SO3=47,OCS=19,H2CO=20,NO=8,HO2=33,CH3=57)
@njit(fastmath=True)
def add(x,nu0,nu,S,ad,gl,cut):
    for i in range(len(nu)):
        a=np.searchsorted(nu0,nu[i]-cut); b=np.searchsorted(nu0,nu[i]+cut); fL=2*gl[i]; fG=1.6651092*ad[i]
        f=(fG**5+2.69269*fG**4*fL+2.42843*fG**3*fL**2+4.47163*fG**2*fL**3+.07842*fG*fL**4+fL**5)**.2; r=fL/f; e=1.36603*r-.47719*r*r+.11116*r**3; h=f/2
        for j in range(a,b): u=(nu0[j]-nu[i])/h; g=np.exp(-.693147*u*u) if u*u<60 else 0.; x[j]+=S[i]*(e/(np.pi*h*(1+u*u))+(1-e)*g*.939437/f)
def main():
    z=np.load(O+"CO2.npz"); T,P,NU=z["T"],z["P"],z["nu"].astype(float)
    for g in (sys.argv[1:] or GAS):
        m=GAS[g]
        if os.path.exists(O+g+".npz"): continue
        try:
            hapi.fetch(g,m,1,740,16700); nu,sw,ga,el,na=[np.array(hapi.getColumn(g,c),float) for c in("nu","sw","gamma_air","elower","n_air")]; M=hapi.molecularMass(m,1); k=(sw>1e-29)&(el>=0); nu,sw,ga,el,na=nu[k],sw[k],ga[k],el[k],na[k]; X=np.zeros((len(P),len(T),len(NU)),np.float32); bad=[]
            for j,t in enumerate(T):
                try: q=hapi.partitionSum(m,1,296.)/hapi.partitionSum(m,1,float(t))
                except Exception: bad.append(float(t)); q=None
                if q is None: continue
                S=sw*q*np.exp(-1.4387769*el*(1/t-1/296.))*(1-np.exp(-1.4387769*nu/t))/(1-np.exp(-1.4387769*nu/296.)); ad=nu*np.sqrt(2*8.314463e7*t/M)/2.99792458e10
                for i,p in enumerate(P): x=np.zeros(len(NU)); add(x,NU,nu,S,ad*1.0,np.maximum(ga*p/1.01325*(296/t)**na,1e-7),25.); X[i,j]=np.log10(np.maximum(x,1e-60))
            ok=[j for j,t in enumerate(T) if float(t) not in bad]
            for j,t in enumerate(T):
                if float(t) in bad: X[:,j]=X[:,min(ok,key=lambda a:abs(a-j))]
            np.savez(O+g+".npz",T=T,P=P,nu=NU,x=X,src="HITRAN lines"); print(g,len(nu),"lines %.0f to %.0f"%(nu.min(),nu.max()),"no partition sum at",bad,"max",float(10**X.max()),flush=True)
        except Exception as e: print(g,repr(e)[:160],flush=True)
    print("DONE")
main()
