"""Masses and densities of the claimed ultradense asteroids from the forced runs plus all other targets, with leave-one-target-out, halves and a null."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import masses as M, numpy as np, pandas as pd, ephem as E, os
from fm import refmass
from encspec import SPEC as SPEC1
SPEC=sorted(set(SPEC1)|({235,282,332,767,1428} if os.path.isdir('data/solarsystem/massf2') else set()))
G=6.6743e-20; f=E.AU**3/86400**2/E.K
def data():
    # forced fits of the second set (all special bodies) replace the first set, which replaces the general bins
    T=[]; s=set()
    for d in ('data/solarsystem/massf2/','data/solarsystem/massf/','data/solarsystem/mass/'):
        a=[t for t in M.load(d) if int(t[0]) not in s] if os.path.isdir(d) else []; T+=a; s|={int(t[0]) for t in a}
    k=[not M.quadbad(t) for t in T]; print('targets dropped for under-resolved flybys',len(k)-sum(k)); return [t for t,q in zip(T,k) if q]
def main():
    T=data(); ref=refmass(); F=M.info(T); keep=sorted(a for a,v in F.items() if v[0]<1. or a in SPEC); ix={a:i for i,a in enumerate(keep)}; print(len(T),'targets',len(keep),'bodies solved')
    # weak prior: 300 percent of the reference mass for ordinary bodies, 100 times for the special ones (free)
    pr=lambda a:100. if a in SPEC else 3.
    x,e,C=M.solve(T,keep,pr); u=pd.read_csv('programs/solarsystem/ultradense_carry2012.csv').set_index('num'); ph=pd.read_parquet('data/solarsystem/cat/phys.parquet').drop_duplicates('number').set_index('number'); rows=[]
    rng=np.random.default_rng(1)
    for a in SPEC:
        if a not in ix: continue
        i=ix[a]; g0=F[a][2]; tt=[(j,t,int(np.flatnonzero(t[1]==a)[0])) for j,t in enumerate(T) if a in t[1]]
        # contribution of every target after removing the other masses at the solution
        inf=[];val=[]
        for j,t,c in tt:
            o=np.array([x[ix[int(q)]] if int(q) in ix else 0. for q in t[1]]); o[c]=0; inf.append(t[2][c,c]); val.append(t[3][c]-t[2][c]@o)
        inf=np.array(inf);val=np.array(val); I=inf.sum(); m=val.sum()/I; loo=(val.sum()-val)/(I-inf); chi=np.sum((val-inf*m)**2/np.maximum(inf,1e-30)); k=np.argsort(-inf); h=rng.random(len(inf))<.5; h1=val[h].sum()/inf[h].sum(); h2=val[~h].sum()/inf[~h].sum()
        D,sD=(float(ph.D[a]),float(max(abs(ph.Dem[a]),abs(ph.Dep[a])))) if a in ph.index and ph.D[a]==ph.D[a] else (np.nan,np.nan); mass=g0*f*(1+x[i])/G; em=g0*f*e[i]/G; vol=np.pi/6*(D*1e3)**3; rho=mass/vol/1e3; er=np.hypot(em/vol/1e3,3*sD/D*rho)
        rows.append(dict(num=a,name=ph.name[a],n=len(tt),mass=mass/1e18,emass=em/1e18,snr=mass/em,D=D,eD=sD,rho=rho,erho_m=em/vol/1e3,erho=er,rho_lit=u.rho.get(a,np.nan),erho_lit=u.erho.get(a,np.nan),mlit=u.M_kg.get(a,np.nan)/1e18,emlit=u.eM_kg.get(a,np.nan)/1e18,sig_excl=(u.M_kg.get(a,np.nan)-mass)/em,chi2dof=chi/max(1,len(inf)-1),top=inf[k[0]]/I,loo_min=(1+loo.min())*g0*f/G/vol/1e3,loo_max=(1+loo.max())*g0*f/G/vol/1e3,h1=(1+h1)*g0*f/G/vol/1e3,h2=(1+h2)*g0*f/G/vol/1e3,ref=g0*f/G/1e18,toptarget=int(tt[k[0]][1][0])))
    d=pd.DataFrame(rows); d.to_csv('programs/solarsystem/ultradense_result.csv',index=False,float_format='%.5g'); pd.set_option('display.width',260); print(d.round(3).to_string())
if __name__=='__main__': main()
