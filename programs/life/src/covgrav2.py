"""Same-star test: Gaia RVS gravity of the CN stars known from LAMOST (0.6 < BP-RP < 0.95), with the method of covgrav.py on bluer stars.
At these colours stars evolve through a continuous range of gravity, which gives many calibrators: r0 = offset from the faint edge of the sequence."""
import numpy as np, pandas as pd, covcn as N, covspec as V, covrun as R
from covfit import *
def main():
    d=derive(pd.read_parquet(D+"cov.parquet",filters=[("bp_rp",">",.6),("bp_rp","<",1.0)])); k=pd.read_parquet(D+"covcoef.parquet"); m=pd.read_csv(D+"ext/tyc1463/cn_census/members.csv"); 
    d=d.merge(k,on="source_id",suffixes=("","_c")); d=d[d[V.C].notna().all(axis=1)]; mem=d.source_id.isin(m.gaia_dr3)
    ok=(d.logg_gspspec.gt(3.0)&d.mh.between(-.6,.6)&d.alphafe.notna()&(d.sn>17)&(d.e_mg<.08)&(d.ruwe<1.25)&(d.ipd_frac_multi_peak<=2)&(d.mg>2)&d.teff_gspspec.between(4800,7000)); print("members in table",int(mem.sum()),"passing",int((mem&ok).sum())); s=d[ok|mem].reset_index(drop=True); s=s[s.mh.notna()&s.alphafe.notna()].reset_index(drop=True)
    x=np.c_[(s.bp_rp-.8)/.1,s.mh/.25]; P=np.array([x[:,0]**i*x[:,1]**j for i in range(4) for j in range(4) if i+j<4]).T; y=s.mg.values.astype(float); c=np.linalg.lstsq(P,y,rcond=None)[0]
    for _ in range(40):                                                                  # lower edge: 90% quantile regression by asymmetric weights
        r=y-P@c; w=np.where(r>0,.9,.1)/np.maximum(abs(r),.02); c=np.linalg.solve((P*w[:,None]).T@P,(P*w[:,None]).T@y)
    s["r0"]=y-P@c; b=np.digitize(s.sn,[17,25,40,70,120,1e4])-1; b=np.clip(b,0,4); v,_=N.vector(); Y=s[V.C].values.astype(float); o=[]
    def terms(q): a=np.c_[(q.bp_rp-.8)/.1,q.mh/.25,q.alphafe/.1].astype(float); return np.array([a[:,0]**i*a[:,1]**j*a[:,2]**l for i in range(4) for j in range(4) for l in range(3) if i+j+l<4]).T
    ref=(s.r0.between(-.25,.1)&~s.source_id.isin(m.gaia_dr3)).values; T=terms(s); F=np.linalg.lstsq(T[ref],Y[ref],rcond=None)[0]; A=Y-T@F
    ev=(s.r0.between(-1.6,-1.0)&(s.sn>30)).values; g=(np.median(A[ev],0)-np.median(A[ref&(s.sn>30)],0))/(.4*(s.r0[ev].median()-s.r0[ref].median())); s["dg"]=np.nan; HH=np.zeros((5,52)); MU=np.zeros((5,52))
    for i in range(5):
        q=b==i; iC=np.linalg.inv(np.cov(A[q&ref].T)+1e-6*np.eye(52)); M=np.c_[g,v]; H=np.linalg.inv(M.T@iC@M)@(M.T@iC); HH[i]=H[0]; MU[i]=A[q&ref].mean(0); z=(A[q]-MU[i])@H.T; s.loc[q,"dg"]=z[:,0]; s.loc[q,"cn"]=z[:,1]
    print("ordinary",ref.sum(),"evolved",ev.sum())
    for lo,hi in((.6,.7),(.7,.8),(.8,.9)):
        for a,e in((-1.6,-1.3),(-1.3,-1),(-1,-.7),(-.7,-.4),(-.4,-.2),(-.2,-.1),(-.1,0),(0,.1),(.1,.3)):
            q=s.r0.between(a,e)&(s.sn>40)&s.bp_rp.between(lo,hi)
            if q.sum()>30: print((lo,hi),(a,e),int(q.sum()),"expected %.2f"%(.4*s.r0[q].median()),"found",np.percentile(s.dg[q],[16,50,84]).round(3))
    Z=s[ref]
    for r in s[s.source_id.isin(m.gaia_dr3)].itertuples():
        dd=((Z.bp_rp-r.bp_rp)/.03)**2+((Z.mh-r.mh)/.08)**2+(np.log(Z.sn/r.sn)/.2)**2; n=Z.loc[dd.nsmallest(300).index]; l,md,h=np.percentile(n.dg,[16,50,84]); lam=m.set_index("gaia_dr3").loc[r.source_id]; e=.4*(r.r0-n.r0.median())
        o.append((r.source_id,lam.kind[:6],r.bp_rp,r.sn,r.mh,lam.feh,r.r0,r.dg-md,(h-l)/2,e,lam.logg,(n.cn<r.cn).mean(),r.alphafe,md))
    o=pd.DataFrame(o,columns="id kind bp_rp sn mh feh_lamost r0 dlogg e equal_mass logg_lamost cnpct alphafe zero".split()); print(o.sort_values("sn").to_string(float_format="%.3g")); q=o[(o.r0>.35)&(o.sn>17)&(o.kind=="member")]; w=1/(q.e**2+.05**2); print(len(q),"mean dlogg %.3f +- %.3f"%((q.dlogg*w).sum()/w.sum(),w.sum()**-.5),"equal mass %.3f"%((q.equal_mass*w).sum()/w.sum()))
    q.to_csv(D+"grav2.csv",index=False); np.savez_compressed(D+"grav2.npz",F=F,H=HH,mu=MU,sn=np.array([17,25,40,70,120,1e4]))
main()
