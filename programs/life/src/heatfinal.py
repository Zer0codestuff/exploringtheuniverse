"""Search 5: injected covers, limits with the energy test, table of all strong heat sources, and the one star that passes (colour of its missing light)."""
import sys,numpy as np,pandas as pd,rvsio as R,heatfit as F; sys.path.insert(0,R.ROOT)
from scipy.stats import chi2
d=pd.read_parquet(R.D+"heat_all.parquet");hi=d.b.abs()>10;use=d.okw3|d.okw4;src=((d.okw3&(d.xw3>=5))|(d.okw4&(d.xw4>=5)));q=d[use&~src&hi];P=np.percentile(q.rs,99.7);sg=1.48*np.median(abs(q.rs-q.rs.median()));rng=np.random.default_rng(5)
base=d[use&hi&~src&d.okw3&d.okw4]
def inject(R0,T,n=40000):
    x=base.sample(n,random_state=int(rng.integers(1e9))).copy();dm=2.5*np.log10(1+R0);fb=2.518021e-8*10**(-.4*(x.phot_g_mean_mag+F.bcg(x.teff.clip(3400,7900))))/(1+R0)
    for b in("w3","w4"):
        h=R0*fb/F.heat(b,1.,T)/F.F0[b]/10**(-.4*F.ZP[b]);x[b+"flux"]=x[b+"flux"]/(1+R0)+h;x["p"+b]/=(1+R0);x["e"+b]=np.hypot(x["e"+b],.03*h);x["x"+b]=(x[b+"flux"]-x["p"+b])/x["e"+b]
    x["rs"]+=dm;x["phot_g_mean_mag"]+=dm;x=F.energy(x);s=(x.xw3>=5)|(x.xw4>=5);gap=(x.rs-x.dmE)/sg
    return s.mean(),(s&(gap>-2)&(x.Rh>=.5*R0)).mean(),(s&(gap.abs()<2)&(x.rs>P)&(x.Rh>=.05)).mean(),(x.Rh[s]/R0).median()
print("width %.3f, 99.7%% %.3f, stars above 10 deg %d"%(sg,P,(use&hi).sum()))
print("injected covers: R, T, seen as heat, heat and energy fit (limit rule), frozen candidate rule, median R found/true")
for T in(100,150,200,300,600):
    for r in(.01,.03,.1,.3,1,3): print("  T %d R %.2f"%(T,r),"%.3f %.3f %.3f %.2f"%inject(r,T))
d["gap"]=(d.rs-d.dmE)/sg;o=[]
for r in(.01,.03,.05,.1,.3): 
    k=src&use&hi&(d.Rh>=.5*r)&(d.gap>-2)&(d.dmE>-9); k2=src&use&hi&(d.Rh>=r)&(d.gap>-2);n=(use&hi).sum();o.append((r,int((src&use&hi&(d.Rh>=r)).sum()),int(k2.sum()),n/(chi2.ppf(.95,2*k2.sum()+2)/2)))
print("limits: R, heat sources above R, of these not too bright for a cover, 1 in n (before recovery)");print(pd.DataFrame(o).round(3).to_string())
t=d[src&use&(d.Rh>=.05)];print("R>=.05:",len(t),"variable",(t.phot_variable_flag=="VARIABLE").sum(),"too bright by >2 sigma",(t.gap<-2).sum(),"below 10 deg",(~hi[t.index]).sum())
print(t[t.gap>=-2][["source_id","dist","b","rs","dmE","gap","xw3","rw3","xw4","rw4","T","Rh","kw"] if "kw" in t else ["source_id","dist","b","rs","dmE","gap","xw3","rw3","xw4","rw4","T","Rh"]].round(3).to_string())
# the star: magnitudes against stars of the same temperature
s=d[d.source_id==4404112795931977984].iloc[0]


nb=d[(d.b.abs()>20)&(d.dist<250)&(d.logg>4.3)&(abs(d.mh-s.mh)<.15)&use&~src]
for T0 in(4511,4389,4297):
    m=nb[abs(nb.teff-T0)<50];l=[]
    for n,f in(("G",lambda x:x.mg),("J",lambda x:x.j_m_2mass-5*np.log10(x.dist/10)),("H",lambda x:x.h_m_2mass-5*np.log10(x.dist/10)),("K",lambda x:x.k_m_2mass-5*np.log10(x.dist/10)),("W1",lambda x:x.w1mpro-5*np.log10(x.dist/10)),("BP-RP",lambda x:x.bp_rp)): y=f(m);l.append("%s %.2f+-%.2f"%(n,f(s)-y.median(),1.48*(y-y.median()).abs().median()))
    print("teff",T0,len(m),"missing:",", ".join(l))
