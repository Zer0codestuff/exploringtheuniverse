"""The five asteroids of comet_five.py from raw public data with the independent fit of nodes/no-hidden-comets-in-main-belt/verify.py (full integration, own code): A2 as assumed, without one Gaia visit, and with the mass of the asteroid met in the close encounter changed (free by a scan)."""
import sys,os; sys.path[:0]=['programs/solarsystem/src','.']; import numpy as np,pandas as pd,importlib.util as iu,time; O='data/solarsystem/five/'; NODE='nodes/no-hidden-comets-in-main-belt/'
s=iu.spec_from_file_location('vf',NODE+'verify.py'); V=iu.module_from_spec(s); s.loader.exec_module(V); S0=V.solve_ivp
def ivp(*a,**k): k['max_step']=MS; return S0(*a,**k)
MS=10.; V.solve_ivp=ivp
if __name__=='__main__':
    import jlib as J,ephem as EP; from vet import find
    iom={k-2000000 for k in EP.ast_gm()}; f=EP.AU**3/86400**2/EP.K; P=pd.read_csv(NODE+'perturbers.csv').set_index('num'); T={}
    for n in (1764,48718,143473,345022,405493):
        w=find(n); z=np.load(w[0]+f'b{w[1]:02d}.npz'); m=z['mc'][z['mc'][:,0]==w[2]]; T[n]=[int(x[1]) for x in m if int(x[1]) not in iom]
        for x in m:
            if int(x[1]) not in P.index: P.loc[int(x[1]),P.columns[0]]=x[2]*f
    P=P.rename(columns={P.columns[0]:'GM_km3_s2'}); P.to_csv(O+'perturbers.csv'); pd.DataFrame(dict(target=list(T),others=[' '.join(map(str,v)) for v in T.values()])).to_csv(O+'check_targets.csv',index=False); V.H=O; V.K=O+'cache/'; E=V.Ephem(); print('ready',flush=True)
    chi=lambda n,**k:V.fit(n,T[n],E,**k)
    for n,day in ((143473,2017.302),(345022,2019.649),(405493,2019.650)):
        a=chi(n); g=V.gaia(n).epoch.values; d=g[np.abs(2010+g/365.25-day).argmin()]; b=chi(n,drop=d); print(n,'A2 %.2f+-%.2f, noise factor %.2f'%(a[0],a[1],a[4]),'| without the transit of %.3f: %.2f+-%.2f, noise factor %.2f'%(2010+d/365.25,b[0],b[1],b[4]),flush=True)
    for n,q in ((48718,3),(1764,445)):
        MS=1.; g0=E.P[q]
        for x in (0.,.25,.5,.75,.9,1.,1.1,1.2,1.3,1.5):
            E.P[q]=g0*x; t=time.time(); a=chi(n); print(n,'mass of (%d) x %.2f (GM %.4f km3/s2): A2 %.2f+-%.2f (%.1f), noise factor %.2f, ground kept %d, %.0f s'%(q,x,g0*x,a[0],a[1],a[0]/a[1],a[4],a[3],time.time()-t),flush=True)
        E.P[q]=g0
