"""Search 5, final numbers: null rates, candidates by energy balance, population test, limits. heatstat.py dev|all"""
import sys, numpy as np, pandas as pd, rvsio as R, heatfit as F
from scipy.stats import chi2
w=sys.argv[1]; d=pd.read_parquet(R.D+f"heat_{w}.parquet"); d["kw"]=d.k_m_2mass-d.w1mpro; hi=d.b.abs()>10; pd.set_option("display.width",250)
src=((d.okw3&(d.xw3>=5))|(d.okw4&(d.xw4>=5))); neg=((d.okw3&(d.xw3<=-5))|(d.okw4&(d.xw4<=-5))); use=d.okw3|d.okw4
print("stars",len(d),"usable",use.sum(),"above 10 deg",(use&hi).sum(),"| heat sources",(src&use).sum(),(src&hi).sum(),"| deficits",(neg&use).sum(),(neg&hi).sum())
# background: sources within 6 arcsec of positions 45 arcsec beside the stars that would be called W3 sources of 5 sigma
for k in("north","east"):
    try: n=F.load(k)
    except ValueError: continue
    ng=len(d.sort_values("source_id").reset_index(drop=True)) ; s=n[(n.w3flux/n.w3sigflux>5)&(n.w1mpro>12)]; m=pd.read_parquet(R.D+"cov_all.parquet",columns=["source_id","b"]).sort_values("source_id").reset_index(drop=True); m["blk"]=np.arange(len(m))//5000; t=m[(m.blk%4==0)&(m.b.abs()>10)]; s=s.merge(t,on="source_id")
    print(k,"positions",len(t),"with an unrelated 5 sigma W3 source within 6 arcsec",len(s),"rate %.5f"%(len(s)/len(t)),"within 3 arcsec %.5f"%((s.sep<3).mean()*len(s)/len(t)))
# frozen candidate rule
q=d[use&~src&hi]; p997=np.percentile(q.rs,99.7); sr=1.48*np.median(abs(q.rs-np.median(q.rs))); e=np.maximum(sr,.06); print("rs of stars without heat: width %.3f, 99.7%% point %.3f"%(sr,p997))
c=d[src&use&(d.Rh>=.05)].copy(); c["gap"]=(c.rs-c.dmE)/e; c["pass"]=(c.gap.abs()<2)&(c.rs>p997); print("R >= 0.05:",len(c),"pass the energy test:",c["pass"].sum()); print(c.sort_values("Rh",ascending=False)[["source_id","dist","phot_g_mean_mag","bp_rp","rs","dmE","gap","pass","xw3","rw3","xw4","rw4","T","Rh","kw","sep","l","b","phot_variable_flag"]].round(3).to_string())
# how far a cover hidden in the heat sources is excluded one by one
h=d[src&use&(d.Rh>.02)&(d.kw<.3)]; sl=lambda y,x: (x*y).sum()/(x*x).sum(); z=h.rs.clip(-.3,.6)-q.rs.median(); b=sl(z,h.dmE); rng=np.random.default_rng(1); nul=[]
for _ in range(1000): nul.append(sl(q.rs.sample(len(h),random_state=int(rng.integers(1e9))).clip(-.3,.6).values-q.rs.median(),h.dmE.values))
print("population test, R > 0.02: %d stars, slope %.2f, shuffled %.2f +- %.2f"%(len(h),b,np.mean(nul),np.std(nul)))
for x in(.02,.05,.1): k=d[src&use&(d.Rh>x)&(d.kw<.3)]; print("  R >",x,len(k),"median missing light [mag] %.3f, needed %.3f"%(k.rs.median() if len(k) else np.nan,k.dmE.median() if len(k) else np.nan))
o=[]
for T in(100,150,200,300,600):
    for x in(1e-3,1e-2,1e-1):
        lim=np.minimum(np.where(d.okw3,d[f"L3_{T}"],np.inf),np.where(d.okw4,d[f"L4_{T}"],np.inf)); n=(hi&(lim<x)); R_=np.where(d.okw3&(d.xw3>=5),d[f"R3_{T}"],0); R4=np.where(d.okw4&(d.xw4>=5),d[f"R4_{T}"],0); k=int((n&(np.maximum(R_,R4)>=x)&src).sum()); up=chi2.ppf(.95,2*k+2)/2; o.append((T,x,int(n.sum()),k,up/max(n.sum(),1)))
o=pd.DataFrame(o,columns="T R stars sources limit95".split()); o["one_in"]=(1/o.limit95).round(); print(o.to_string()); o.to_csv(R.D+f"heat_limits_{w}.csv",index=False)
