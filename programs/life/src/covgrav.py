"""Search 4: surface gravity of the too-faint stars from their spectra, by comparison with evolved stars of the same colour and metallicity.
At fixed colour, [M/H], [alpha/Fe] the coefficient anomaly A changes with gravity along a direction g, measured on subgiants (r0 = photometric offset from the main sequence, -1.6 to -1.1 mag).
Fit A = x g + y CN + noise (covariance of ordinary stars). x = gravity offset in dex if dlogg = 0.4 dM_G (equal mass, equal Teff).
Every star is then compared with 300 ordinary stars nearest in colour, [M/H] and S/N: zero point and error are empirical."""
import sys, numpy as np, pandas as pd, covcn as N, covspec as V
D="data/life/"; SNB=[20,27,36,50,70,100,150,1e4]
def run(lo=.85,hi=1.15,ev=(-1.6,-1.1)):
    from covfit import X,fit
    a=pd.read_parquet(D+"cov_all.parquet"); dev=a[a.half==0]; v0=pd.read_parquet(D+"covfinal.parquet"); c0,_=fit(dev)
    s=a.reset_index(drop=True); s["r0"]=s.mg-X(s)@c0; s=s[s.bp_rp.between(lo-.03,hi+.05)].reset_index(drop=True); od=((abs(s.r0)<.12)&(abs(s.rs)<.12)).values
    Y=s[V.C].values.astype(float); x=N.P(s); ref=np.linalg.lstsq(x[od],Y[od],rcond=None)[0]; A=Y-x@ref; e=(s.r0.between(*ev)&(s.sn>30)).values
    g=(np.median(A[e],0)-np.median(A[od&(s.sn>30)],0))/(.4*s.r0[e].median()); v,_=N.vector(); s["dg"]=np.nan; s["cn"]=np.nan      # g: change per +1 dex
    b=np.digitize(s.sn,SNB)-1
    for i in range(7):
        k=b==i; C=np.cov(A[k&od].T)+1e-6*np.eye(52); iC=np.linalg.inv(C); M=np.c_[g,v]; q=np.linalg.inv(M.T@iC@M)@(M.T@iC); p=(A[k]-A[k&od].mean(0))@q.T; s.loc[k,"dg"]=p[:,0]; s.loc[k,"cn"]=p[:,1]
    print("ordinary",od.sum(),"evolved",e.sum())
    for w in((.85,.95),(.95,1.05),(1.05,1.15)):
        for a,c in((-1.9,-1.6),(-1.6,-1.3),(-1.3,-1.1),(-1.1,-.95),(-.9,-.6),(-.5,-.2),(-.15,-.05),(-.05,.05),(.05,.15),(.15,.3)):
            k=s.r0.between(a,c)&(s.sn>50)&s.bp_rp.between(*w)
            if k.sum()>30: z=np.percentile(s.dg[k],[16,50,84]); print(w,(a,c),int(k.sum()),"0.4 dM_G %.2f"%(.4*s.r0[k].median()),"found",z.round(3))
    o=[]; Z=s[od]
    for r in s[s.source_id.isin(v0.source_id[v0.cls!="not grey"])].itertuples():
        d=((Z.bp_rp-r.bp_rp)/.03)**2+((Z.mh-r.mh)/.08)**2+(np.log(Z.sn/r.sn)/.2)**2; n=Z.loc[d.nsmallest(300).index]; l,m,h=np.percentile(n.dg,[16,50,84]); o.append((r.source_id,r.rs,r.sn,r.bp_rp,r.mh,r.dg-m,(h-l)/2,(n.dg<r.dg).mean(),.4*r.rs))
    o=pd.DataFrame(o,columns=["source_id","rs","sn","bp_rp","mh","dlogg","e","pct","equal_mass"]).merge(v0[["source_id","cls","cnz"]],on="source_id"); o["zero_sig"]=o.dlogg/o.e; o["mass_sig"]=(o.dlogg-o.equal_mass)/o.e; print(o.sort_values("cnz").to_string(float_format="%.3g"))
    for nm,k in(("CN",o.cnz>4),("no CN",o.cnz<=4)):
        q=o[k]; w=1/(q.e**2+.05**2); print(nm,len(q),"mean dlogg %.3f +- %.3f"%((q.dlogg*w).sum()/w.sum(),w.sum()**-.5),"equal mass would give %.3f"%((q.equal_mass*w).sum()/w.sum())); print("   median",q.dlogg.median())
    return o
if __name__=="__main__": run()
