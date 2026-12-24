"""Search 4 census. covrun.py dev  -> development half (out-of-fold residuals) and model file; covrun.py held -> held-out half with the frozen model.
Output data/life/cov_{dev,held}.parquet with rs, and the effective number of stars N(f) in which a grey cover of fraction f would have been found."""
import sys, pickle, numpy as np, pandas as pd, covspec as V
from covfit import *
THR=0.40
def sample(h):
    d=load(h); c=np.load(D+"cov_dfx.npy"); d["dfx"]=d.fx-np.polyval(c,d.bp_rp-1.2)
    d=d[d.logg_gspspec.gt(3.3)&d.bp_rp.between(.85,1.9)&d.mh.between(-.6,.6)&d.alphafe.notna()&(d.rvs_spec_sig_to_noise>20)&(d.e_mg<.075)&(d.mg>4)&(d.ruwe<1.25)&(d.dfx.abs()<.02)&(d.ipd_frac_multi_peak<=2)&d.teff_gspspec.between(3700,6300)]
    k=pd.read_parquet(D+"covcoef.parquet"); d=d.merge(k,on="source_id",suffixes=("","_c")).reset_index(drop=True); return d[d[V.C].notna().all(axis=1)].reset_index(drop=True)
def neff(s,F=(.2,.3,.4,.5,.6,.7,.8,.9,.95)):
    """dim every star by f: its spectrum S/N and parallax error follow the empirical relations with magnitude"""
    g=s.phot_g_mean_mag.values; b=np.arange(6,17,.25); md=lambda y: pd.Series(y).groupby(np.digitize(g,b)).median()
    a=np.polyfit(g,np.log10(s.rvs_spec_sig_to_noise),2); o=[]
    pe=s.parallax_error.values
    for f in F:
        m=-2.5*np.log10(1-f); sn=np.where(g+m<13.8,s.rvs_spec_sig_to_noise*10**(-.2*m),s.rvs_spec_sig_to_noise*10**(-.4*m))    # photon noise, then read noise
        e=pe*np.where(g+m<13,1.,10**(.2*(g+m-np.maximum(g,13)))); ok=(sn>20)&(2.17*e/s.parallax<.075)&(s.rs+m>THR); o.append((f,round(m,3),int(ok.sum())))
    return pd.DataFrame(o,columns=["f","dm","N"])
def main(h):
    if h=="all":                                                                     # final run: both halves, frozen model, in "half" the split
        s=pd.concat([sample(q).assign(half=q) for q in(0,1)],ignore_index=True)
        s["rs"]=np.concatenate([s.mg.values[i:i+50000]-V.predict(s.iloc[i:i+50000],pickle.load(open(D+"cov_model_frozen.pkl","rb"))) for i in range(0,len(s),50000)])
        s.to_parquet(D+"cov_all.parquet"); print("stars",len(s),"by half",s.half.value_counts().to_dict())
        for q in(0,1): print(q,"above",{t:int((s.rs[s.half==q]>t).sum()) for t in(.3,.4,.5,.6,.75,1,1.5)})
        return
    s=sample(0 if h=="dev" else 1); print(h,"stars",len(s))
    if h=="dev":
        c0,_=fit(s); s["r0"]=s.mg-X(s)@c0; s["rs"],mod=V.train(s); pickle.dump(mod,open(D+"cov_model.pkl","wb"))
    else: s["rs"]=s.mg-V.predict(s,pickle.load(open(D+"cov_model.pkl","rb")))
    for lo,hi in((10,20),(20,40),(40,80),(80,900)): z=s.rs[s.sn.between(lo,hi)]; print("bin S/N",lo,hi,len(z),np.percentile(z,[16,50,84,95,99,99.9]).round(3) if len(z)>9 else "")
    print("above",{t:int((s.rs>t).sum()) for t in(.25,.3,.35,.4,.5,.6,.75,1,1.5,2)}); print(neff(s).to_string())
    s.to_parquet(D+f"cov_{h}.parquet"); print(s[s.rs>THR].sort_values("rs",ascending=False)[["source_id","ra","dec","rs","bp_rp","mg","teff","mh","alphafe","dist","b","sn","chi","phot_g_mean_mag","ruwe"]].to_string(float_format="%.4g"))
if __name__=="__main__": main(sys.argv[1])
