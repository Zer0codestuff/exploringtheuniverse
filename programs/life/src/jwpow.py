"""Proposal C, step 2: what could the published spectra of the 16 cool planets show? Expected significance of each gas and pair with the real errors and wavelengths. No look at the measured depths.
Isothermal atmosphere, height z = H ln(P0 X s / (mu m g) sqrt(2 pi R / H)), surface or cloud top at Pc. Free for every table: offset, slope and curvature in wavelength and a starspot pattern (water bands of a cooler star)."""
import numpy as np,pandas as pd,os,sys
from astropy.io import ascii
D="data/life/jw/"; NU=np.arange(800,11500,.02); GAS=["H2O","CO2","O3","N2O","CO","CH4","NH3"]; XS={g:np.load(D+f"xs_{g}.npz") for g in GAS if os.path.exists(D+f"xs_{g}.npz")}
USE=[0,1,7,2,4,5,3,6,11,15,16,17,18,19,20,21,22,23,24,25,26,27,28,30,31,38,39,40,42,53]; L=pd.read_parquet(D+"cool.parquet").reset_index(drop=True).loc[USE]
k_,mH,G=1.380649e-16,1.6605e-24,6.674e-8; RE,ME,RS=6.371e8,5.972e27,6.957e10
def sig(T):
    o={}
    for g,z in XS.items(): i=int(np.clip(np.searchsorted(z["T"],T)-1,0,1)); f=np.clip((T-z["T"][i])/100,-.5,1.5); o[g]=np.exp((1-f)*np.log(z["x"][i]+1e-45)+f*np.log(z["x"][i+1]+1e-45))
    return o
def table(x):
    t=ascii.read(D+os.path.basename(x.spec_path),format="ipac").to_pandas(); e=(t.PL_TRANDEPERR1.abs()+t.PL_TRANDEPERR2.abs())/2/100; k=e.notna()&(e>0); w=t.CENTRALWAVELNG[k].values; b=t.BANDWIDTH[k].fillna(np.median(np.diff(np.sort(w)))).values.astype(float); b=np.where(b>0,b,np.median(np.diff(np.sort(w)))); return w,b,e[k].values,t.PL_TRANDEP[k].values/100
def binned(z,w,b):
    c=np.r_[0,np.cumsum(z)]; a=np.clip(((1e4/(w+b/2)-800)/.02).astype(int),0,len(z)-2); h=np.clip(((1e4/(w-b/2)-800)/.02).astype(int),a+1,len(z)-1); return (c[h]-c[a])/(h-a)
SC={"rocky, today's Earth":dict(mu=28.6,Pc=.3e6,X=dict(H2O=3e-6,CO2=4e-4,O3=1e-6,N2O=3e-7,CH4=1.8e-6)),
    "rocky, young Earth with life":dict(mu=28.6,Pc=.3e6,X=dict(H2O=3e-6,CO2=1e-2,CH4=1e-3,O3=1e-7)),
    "rocky, best case for ozone":dict(mu=28.6,Pc=1e6,X=dict(H2O=1e-6,CO2=1e-2,O3=1e-5,CH4=1e-3)),
    "hydrogen-rich, ocean":dict(mu=2.6,Pc=1e4,X=dict(H2O=1e-4,CO2=1e-2,CH4=1e-2,CO=1e-5,NH3=1e-6,O3=1e-6))}
def heights(S,X,mu,T,g,R,Pc):
    H=k_*T/(mu*mH*g); s=sum(X[q]*S[q] for q in X if q in S); return np.maximum(0,H*np.log(np.maximum(Pc*s/(mu*mH*g)*np.sqrt(2*np.pi*R/H),1e-30))),H
def main():
    out=[]
    for n,q in L.groupby("pl_name"):
        r=q.iloc[0]; T=float(np.clip(r.pl_eqt,180,450)); g=G*r.pl_bmasse*ME/(r.pl_rade*RE)**2; R=r.pl_rade*RE; Rs=r.st_rad*RS; S=sig(T); tb=[table(x) for x in q.itertuples()]
        for sn,sc in SC.items():
            if (r.pl_rade>2.2 and "rocky" in sn) or (r.pl_rade<1.6 and "hydrogen" in sn): continue
            z0,H=heights(S,sc["X"],sc["mu"],T,g,R,sc["Pc"]); row=dict(planet=n,Teq=r.pl_eqt,case=sn,H_km=H/1e5,ppm_per_H=2*R*H/Rs**2*1e6); 
            def dchi(drop):
                X={a:v for a,v in sc["X"].items() if a not in drop}; z1=heights(S,X,sc["mu"],T,g,R,sc["Pc"])[0] if X else 0*z0; c=0
                for w,b,e,_ in tb:
                    ok=w<12.4; w,b,e=w[ok],b[ok],e[ok]; m=(binned(z0,w,b)-binned(z1,w,b))*2*R/Rs**2/e; u=(w-w.mean())/np.ptp(w); sp=binned(np.log1p(S["H2O"]*1e21),w,b); N=np.c_[np.ones(len(w)),u,u*u,sp/sp.max()]/e[:,None]; m=m-N@np.linalg.lstsq(N,m,rcond=None)[0]; c+=(m**2).sum()
                return c**.5
            row["all"]=dchi(list(sc["X"]))
            for a in("CO2","CH4","O3","H2O"): row[a]=dchi([a]) if a in sc["X"] else 0.
            out.append(row)
    o=pd.DataFrame(out).sort_values(["case","Teq"]); o.to_csv(D+"power.csv",index=False); print(o.round(2).to_string(index=False))
main()
