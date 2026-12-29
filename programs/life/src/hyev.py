"""Goal 1, step 3: evidence of a spectrum (or of thousands) from a bank of prior draws. The offset (reference pressure, flat in log P over 7 decades) is integrated by hand."""
import numpy as np
from scipy.special import ndtr
def prep(m,H1,ok,R,Rs,e):
    "m[draw,k,bin] ppm above 10 bar; H1 scale height in ppm. Returns flat arrays"
    n,K,b=m.shape; w=1/e**2; M=m.reshape(-1,b); s=(M@w)/w.sum(); return dict(D=(M-s[:,None])/e,s=s,W=np.repeat(H1,K)*np.log(1e7),ok=np.repeat(ok,K),base=(R*6.371e8/(Rs*6.957e10))**2*1e6,sc=w.sum()**-.5,e=e,w=w)
def lnZ(B,Y,chunk=200,full=False):
    "Y[spectrum,bin] ppm -> ln evidence and effective number of draws"
    e,w=B["e"],B["w"]; ym=(Y@w)/w.sum(); d=(Y-ym[:,None])/e; dd=(d**2).sum(1); sc=B["sc"]; lo=B["base"]+B["s"]-B["W"]; hi=B["base"]+B["s"]; lw=np.where(B["ok"],np.log(np.sqrt(2*np.pi)*sc/B["W"]),-1e30)-.5*(B["D"]**2).sum(1); nrm=-.5*len(e)*np.log(2*np.pi)-np.log(e).sum(); out=np.empty(len(Y)); ess=out.copy(); P=[]
    a0,a1=ym.min(),ym.max(); keep=(lo<a1+7*sc)&(hi>a0-7*sc)&B["ok"]; edge=np.where(((lo>a0-7*sc)|(hi<a1+7*sc))[keep])[0]; DT=B["D"][keep].T.astype(np.float32); lk=lw[keep]; n=len(lw)
    for a in range(0,len(Y),chunk):
        i=slice(a,a+chunk); c=(d[i].astype(np.float32)@DT).astype(float)+lk
        if len(edge): v=ym[i][:,None]; c[:,edge]+=np.log(np.clip(ndtr((hi[keep][edge]-v)/sc)-ndtr((lo[keep][edge]-v)/sc),1e-300,1))
        m=c.max(1); c-=m[:,None]; np.exp(c,out=c); s=c.sum(1); out[i]=m+np.log(s/n)-.5*dd[i]+nrm; ess[i]=s**2/(c**2).sum(1)
        if full: q=np.zeros((len(c),n)); q[:,keep]=c/s[:,None]; P.append(q)
    return (out,ess,np.concatenate(P)) if full else (out,ess)
def flat(Y,e,lo=0.,hi=None):
    "evidence of a flat line, depth uniform from 0 to twice the mean"
    w=1/e**2; ym=(Y@w)/w.sum(); hi=2*ym if hi is None else hi; return -.5*(((Y-ym[:,None])/e)**2).sum(1)-.5*len(e)*np.log(2*np.pi)-np.log(e).sum()+np.log(np.sqrt(2*np.pi/w.sum())/(hi-lo))
def sigma(lnB):
    "the conversion used in the papers: Sellke et al. 2001, B = -1/(e p ln p), p two-sided"
    from scipy.optimize import brentq; from scipy.stats import norm
    f=lambda b: norm.isf(brentq(lambda lp: -1-lp-np.log(-lp)-b,-700,-1.0000001)/1 if 0 else np.exp(brentq(lambda lp:-1-lp-np.log(-lp)-b,-700,-1.0000001))/2) if b>0 else 0.
    return np.vectorize(f)(lnB)
if __name__=="__main__": print("ln B 1, 2, 2.86, 3, 3.81, 5 = sigma",sigma(np.array([1,2,2.86,3,3.81,5.])).round(2))
