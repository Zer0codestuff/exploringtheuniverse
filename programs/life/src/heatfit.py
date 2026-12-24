"""Search 5: mid-infrared excess of the 558,846 stars of search 4 against a photosphere fitted on half 0, and the energy balance (rules frozen in LOG.md, 2026-12-24 01:05).
heatfit.py 0 : development half only. heatfit.py 1 : both halves with the model of half 0 (saved in data/life/heat_model.npz)."""
import glob, sys, numpy as np, pandas as pd, rvsio as R
H=6.62607e-34; C=2.99792e8; KB=1.380649e-23; SB=5.670374e-8
LAM={"w3":11.5608e-6,"w4":22.0883e-6}; F0={"w3":31.674e-26,"w4":8.363e-26}; ZP={"w3":18.0,"w4":13.0}   # Wright et al. 2010 (W/m2/Hz), zero points of the profile fluxes
TT=np.array([100,141,200,283,400,566,800.]); FC={"w3":[2.6588,1.4002,1.0006,.8791,.8622,.8833,.9125],"w4":[1.0032,.9852,.9833,.9865,.9903,.9935,.9958]}
def fc(b,T): return np.interp(np.log(T),np.log(TT),FC[b])
def bnu(lam,T): nu=C/lam; return 2*H*nu**3/C**2/np.expm1(H*nu/KB/T)
def heat(b,F,T): return F*SB*T**4/(np.pi*bnu(LAM[b],T)*fc(b,T))             # band flux density (W/m2/Hz, catalogue convention) -> W/m2 of a black body of temperature T
def bcg(T):                                                                  # Andrae et al. 2018
    x=T-5772.; a=6e-2+6.731e-5*x-6.647e-8*x**2+2.859e-11*x**3-7.197e-15*x**4; b=1.749+1.977e-3*x+3.737e-7*x**2-8.966e-11*x**3-4.183e-14*x**4; return np.where(T>=4000,a,b)
def design(d): x=(d.bp_rp.values-1.2)/.3; m=np.nan_to_num(d.mh.values.astype(float)); return np.c_[np.ones(len(d)),x,x**2,x**3,x**4,m,m*x,m*x*x]
def load(kind="star"): return pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(R.D+f"heat/{kind}_*.parquet"))])
def table(half):
    d=pd.read_parquet(R.D+"cov_all.parquet",columns=["source_id","ra","dec","l","b","pmra","pmdec","parallax","phot_g_mean_mag","bp_rp","teff","mh","logg","dist","mg","sn","half","rs","ag","radial_velocity","ruwe","phot_variable_flag","vbroad"]); d=d[d.half.isin(half)]
    w=load(); w=w.rename(columns=dict(ra="ra_w",dec="dec_w")); return d.merge(w,on="source_id")
def fit(d,b,mod=None):
    fl,e=d[b+"flux"].astype(float),d[b+"sigflux"].astype(float); k=d.k_m_2mass.astype(float); ph=10**(-.4*(k-ZP[b])); col=2.5*np.log10(fl.clip(1e-9)/ph); X=design(d)[:,:8 if b=="w3" else 2]   # K - Wx
    if mod is None:
        s=1.0857*e/fl; g=(fl/e>12)&(d.half==0)&np.isfinite(col)&(d.cc_flags.str[int(b[1])-1]=="0")&(d.ext_flg=="0")&(k>(6 if b=="w3" else 3)); w=1/np.hypot(s,.03)
        for _ in range(12): c=np.linalg.lstsq(X[g]*w[g].values[:,None],(col*w)[g],rcond=None)[0]; r=col-X@c; g2=g&(abs(r)<3*np.hypot(1.48*r[g].abs().median(),s)); 
        r=(col-X@c)[g2]; q=r[(s[g2]<.025 if b=="w3" else s[g2]<.06)]; sc=max(.01,np.sqrt(max((1.48*(q-q.median()).abs().median())**2-(s[q.index].median())**2,0))); mod=np.r_[c,sc]; print(b,"stars in the fit",int(g2.sum()),"scatter of the photosphere [mag]",round(sc,4))
    p=ph*10**(.4*(X@mod[:-1])); d["p"+b]=p; d["x"+b]=(fl-p)/np.sqrt(e**2+(mod[-1]*p)**2); d["r"+b]=fl/p; d["e"+b]=np.sqrt(e**2+(mod[-1]*p)**2); d["ok"+b]=(d.cc_flags.str[int(b[1])-1]=="0")&(d.ext_flg=="0")&np.isfinite(fl)&np.isfinite(k)&(e>0); return mod
def energy(d):
    """heat over light still seen: R at the best temperature and at fixed temperatures"""
    fb=2.518021e-8*10**(-.4*(d.phot_g_mean_mag+bcg(d.teff.clip(3400,7900)))); f={b:(d[b+"flux"]-d["p"+b])*10**(-.4*ZP[b])*F0[b] for b in("w3","w4")}
    T=np.geomspace(60,1000,80); q=np.array([heat("w4",1.,t)/heat("w3",1.,t) for t in T]); ratio=(f["w3"].clip(1e-40)/f["w4"].clip(1e-40)).values   # f3/f4 rises with T; ratio of band fluxes for a black body = [heat w4 unit]/[heat w3 unit]
    Tb=np.interp(ratio,q,T); two=(d.xw3>3)&(d.xw4>3); 
    for t in(100,150,200,300,600): d[f"R3_{t}"]=heat("w3",f["w3"],t)/fb; d[f"R4_{t}"]=heat("w4",f["w4"],t)/fb; d[f"L3_{t}"]=heat("w3",5*d.ew3*10**(-.4*ZP["w3"])*F0["w3"],t)/fb; d[f"L4_{t}"]=heat("w4",5*d.ew4*10**(-.4*ZP["w4"])*F0["w4"],t)/fb
    lo=np.minimum.reduce([heat("w3",1.,t) for t in np.arange(100,601,10)]); lo4=np.minimum.reduce([heat("w4",1.,t) for t in np.arange(100,601,10)])
    d["T"]=np.where(two,Tb,np.nan); d["Rh"]=np.where(two,heat("w4",f["w4"].values,Tb)/fb,np.where(d.xw3>=d.xw4,lo*f["w3"]/fb,lo4*f["w4"]/fb)); d["dmE"]=2.5*np.log10(1+d.Rh.clip(0)); return d
if __name__=="__main__":
    full=len(sys.argv)>1 and sys.argv[1]=="1"; d=table([0,1] if full else [0]); print("stars with AllWISE",len(d)); m=np.load(R.D+"heat_model.npz") if full else {}
    M={b:fit(d,b,m[b] if full else None) for b in("w3","w4")}
    if not full: np.savez(R.D+"heat_model.npz",**M)
    d=energy(d); d.to_parquet(R.D+f"heat_{'all' if full else 'dev'}.parquet"); pd.set_option("display.width",270)
    for b in("w3","w4"):
        x=d[d["ok"+b]]; print(b,"usable",len(x),"excess/deficit beyond 3,4,5,7,10 sigma:",[(int((x["x"+b]>s).sum()),int((x["x"+b]<-s).sum())) for s in(3,4,5,7,10)],"width",round(1.48*(x["x"+b]-x["x"+b].median()).abs().median(),2),"median",round(x["x"+b].median(),2))
    h=d[(d.okw3&(d.xw3>=5))|(d.okw4&(d.xw4>=5))]; h.to_parquet(R.D+f"heat_src_{'all' if full else 'dev'}.parquet"); print("heat sources",len(h)); print(h.sort_values("Rh",ascending=False)[["source_id","dist","phot_g_mean_mag","bp_rp","rs","k_m_2mass","w1mpro","w3mpro","xw3","rw3","xw4","rw4","T","Rh","dmE","sep","nb","w3rchi2","w1rchi2","b"]].head(60).round(3).to_string())
