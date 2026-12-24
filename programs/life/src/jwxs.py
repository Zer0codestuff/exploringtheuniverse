"""Proposal C, step 1: cross sections of the gases from HITRAN lines (data/life/venv). Voigt, 0.05 bar, 200 to 450 K, grid of 0.02 cm-1, 800 to 11500 cm-1 -> data/life/jw/xs_<gas>.npz (float32, cm2 per molecule)."""
import os,sys,numpy as np,hapi
from numba import njit,prange
from scipy.special import wofz
O=os.path.abspath("data/life/jw/hit"); os.makedirs(O,exist_ok=True); hapi.db_begin(O)
GAS=dict(H2O=(1,18.),CO2=(2,44.),O3=(3,48.),N2O=(4,44.),CO=(5,28.),CH4=(6,16.),O2=(7,32.),NH3=(11,17.)); NU=np.arange(800,11500,.02); TT=(200.,300.,400.); P=.05
@njit(fastmath=True)
def add(x,x0,dx,nu,S,ad,gl,cut):
    for i in range(len(nu)):
        a=int((nu[i]-cut-x0)/dx)+1; b=int((nu[i]+cut-x0)/dx)+1; a=max(a,0); b=min(b,len(x)); g=gl[i]; d=ad[i]; fL=2*g; fG=1.17741*d; f=(fG**5+2.69269*fG**4*fL+2.42843*fG**3*fL**2+4.47163*fG**2*fL**3+.07842*fG*fL**4+fL**5)**.2; r=fL/f; e=1.36603*r-.47719*r*r+.11116*r**3; h=f/2; f2=max(f,dx); h=f2/2     # pseudo-Voigt; never narrower than one step, area kept
        for j in range(a,b): u=(x0+j*dx-nu[i])/h; x[j]+=S[i]*(e/(np.pi*h*(1+u*u))+(1-e)*np.exp(-.693147*u*u)*.939437/f2)
for g,(m,M) in GAS.items():
    f=f"data/life/jw/xs_{g}.npz"
    if os.path.exists(f): continue
    try: hapi.fetch(g,m,1,800,11500)
    except Exception as e: print("fetch",g,repr(e)[:200]); continue
    nu,sw,ga,el,na=[np.array(hapi.getColumn(g,c),float) for c in("nu","sw","gamma_air","elower","n_air")]; k=sw>1e-30 if g!="O2" else sw>0; nu,sw,ga,el,na=nu[k],sw[k],ga[k],el[k],na[k]; o=[]
    for T in TT:
        q=hapi.partitionSum(m,1,296.)/hapi.partitionSum(m,1,T); S=sw*q*np.exp(-1.4387769*el*(1/T-1/296.))*(1-np.exp(-1.4387769*nu/T))/(1-np.exp(-1.4387769*nu/296.)); ad=nu*np.sqrt(8.314e7*T/M)/2.998e10; gl=ga*P/1.013*(296/T)**na; x=np.zeros(len(NU)); add(x,800.,.02,nu,S,ad,gl,25.); o.append(x.astype(np.float32))
    np.savez(f,T=np.array(TT),x=np.array(o)); print(g,len(nu),[float(v.max()) for v in o],flush=True)
