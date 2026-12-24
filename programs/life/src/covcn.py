"""CN index of the main-sequence sample from the stored coefficients: anomaly of the coefficients at fixed BP-RP, [M/H], [alpha/Fe] projected on the CN red system template."""
import sys, numpy as np, pandas as pd, covspec as V, linefind as L, rvsio as R, cntemp
hp=lambda a: a-np.convolve(np.pad(a,60,mode="reflect"),np.ones(121)/121,"valid")
def P(q):
    a=np.c_[(q.bp_rp-1.2)/.25,q.mh/.25,q.alphafe/.1].astype(float); o=[np.ones(len(a))]+list(a.T)+[a[:,i]*a[:,j] for i in range(3) for j in range(i,3)]+[a[:,0]**i*a[:,1]**j for i in range(4) for j in range(4) if 2<i+j<5]; return np.array(o).T
def vector(shift=0,T=5000.):
    Q=L.basis(40); Q=Q if Q.shape[0]==R.NB else Q.T; g=np.roll(hp(cntemp.template(T)),shift); k=np.ones(R.NB,bool)
    for a,b in((850.03,.6),(854.44,1),(866.45,1)): k&=abs(R.WL-a)>b
    G=g*k; G/=np.sqrt((G**2).sum()); v=-(Q.T@G); return v,np.sqrt((v**2).sum())
def index(s,ref=None):
    """returns (index in sigma of ordinary stars at that S/N, coefficient anomalies, model)"""
    Y=s[V.C].values.astype(float)
    if ref is None:
        ok=(abs(s.rs)<.15)&s.mh.between(-.55,.6); ref=np.linalg.lstsq(P(s[ok]),Y[ok],rcond=None)[0]
    A=Y-P(s)@ref; return A,ref
if __name__=="__main__":
    s=pd.read_parquet("data/life/cov_dev.parquet"); A,ref=index(s); v,cap=vector(); print("share of the CN pattern inside the basis",cap**2)
    a=A@v/cap**2; o=(abs(s.rs)<.15); a-=np.median(a[o]); s["cn"]=a; sg=lambda x:1.48*np.median(abs(x-np.median(x)))
    b=np.digitize(s.sn,[25,30,40,55,80,130]); S=np.array([sg(a[o&(b==i)]) for i in range(7)]); print("scatter by S/N",S.round(4)); s["cnz"]=a/S[b]
    for q in((-9,-.5),(-.5,-.3),(-.3,-.1),(-.1,0),(0,.1),(.1,.2),(.2,.25),(.25,.3),(.3,.4),(.4,2)):
        k=(s.rs>q[0])&(s.rs<=q[1]); print(q,int(k.sum()),"median cnz %.2f"%s.cnz[k].median(),"share >3: %.4f"%(s.cnz[k]>3).mean(),">4:",int((s.cnz[k]>4).sum()),"< -3: %.4f"%(s.cnz[k]<-3).mean())
    n=[]
    for d in range(-200,201,5):
        if abs(d)<10: continue
        w,cw=vector(d); x=A@w/cw**2; x-=np.median(x[o]); k=s.rs>.4; n.append(np.mean(x[k]/np.array([sg(x[o&(b==i)]) for i in range(7)])[b[k]]))
    print("mean cnz of rs>0.4:",s.cnz[s.rs>.4].mean(),"shifted templates: mean, sd, max",np.mean(n),np.std(n),np.max(n))
    print(s[(s.rs>.3)].sort_values("rs",ascending=False)[["source_id","rs","cnz","sn","bp_rp","mh"]].to_string()); print(s[(s.cnz>5)].sort_values("cnz",ascending=False)[["source_id","rs","cnz","sn","bp_rp","teff","mh","alphafe","dist","vt" if "vt" in s else "mg","chi"]].head(40).to_string(float_format="%.3g"))
    s.to_parquet("data/life/cov_dev_cn.parquet")
