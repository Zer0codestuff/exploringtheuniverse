"""Proposal B, step 7: injections through the frozen rule, and limits in grams for every dwarf with a temperature."""
import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from pmlines import ALL,strength; from pmana import stat; import pmphys as P; D="data/life/pm/"
sc=pd.read_csv(D+"lit/scores.csv"); sc["id"]=sc.dp_id.str.replace(":","_"); LN={"Pm2":(4186.03,145,17.7,3),"Tc1":(4031.63,98,4.2e6,2)}; T=[]
print(pd.read_csv(D+"ew_grid.csv").groupby(["el","line"]).size())
for h in("dev","held"):
    m=pd.read_parquet(D+f"m_{h}.parquet"); q=np.load(D+f"R_{h}.npz")
    for e,(l,A,hl,nmin) in LN.items():
        R=q[e]; k=np.isfinite(R[:,0]).sum(1)>=min(4,R.shape[2]//2); R=R[k]; mm=m[k].reset_index(drop=True); s=strength(ALL[e],5800.); s=s/s.max(); z,W,li,amp,err=stat(R,e); th=np.full(len(R),np.nan)
        for a in(.5,.75,1,1.25,1.5,1.75,2,2.5,3,3.5,4,5,6,8,10,15,20,30):
            R2=R[:,0]+a*s; z0=z[:,0]+a/(err*W[0]); V=(np.where(li!=0,(R[:,0]-np.nanmedian(R[:,0],0))/np.where(li!=0,li,1),np.nan))**2; l2=(R[:,0]-np.nanmedian(R[:,0],0)+a*s)/np.sqrt(V); ok=(z0>6)&((l2>2).sum(1)>=nmin)&((l2<-3).sum(1)==0); th=np.where(np.isnan(th)&ok,a,th)
        o=mm[["id","name","star","snr"]].copy(); o["el"]=e; o["z"]=z[:,0]; o["amp"]=amp; o["err"]=err*W[0]; o["det"]=th; T.append(o)
t=pd.concat(T).merge(sc[["id","teff","logg"]],on="id",how="left"); t["ul"]=np.maximum(t.amp,0)+3*t.err
print(t.groupby("el").agg(n=("star","size"),stars=("star","nunique"),err=("err","median"),det50=("det","median"),det90=("det",lambda v:np.nanpercentile(v.fillna(99),90)),ul=("ul","median")))
d=t[(t.logg>3.8)&t.teff.between(4500,8000)].copy()
for e,(l,A,hl,_) in LN.items():
    i=d.el==e; w=np.array([P.per_abundance(e,l,x) for x in d.teff[i]]); d.loc[i,"eps"]=np.log10(d.ul[i]/w); d.loc[i,"t"]=P.grams(d.eps[i].values,A,d.teff[i].values)/1e6; d.loc[i,"tyr"]=d.t[i]*np.log(2)/hl
d=d.sort_values("err").drop_duplicates(["star","el"]); d["bin"]=pd.cut(d.teff,[4500,5000,5500,6000,6500,7000,7500,8000]); print(d.groupby(["el","bin"],observed=True).agg(n=("t","size"),ul_mA=("ul","median"),eps=("eps","median"),tonnes=("t","median"),best=("t","min"),per_year=("tyr","median")).to_string(float_format=lambda x:"%.3g"%x))
d.to_csv(D+"limits.csv",index=False); print(d.sort_values("t").groupby("el").head(8)[["name","el","teff","logg","snr","ul","eps","t","tyr"]].to_string())
