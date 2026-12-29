"""Proposal B, step 6: the stars above the limit, line by line, and the known peculiar stars."""
import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from pmlines import ALL,strength; from pmana import stat; D="data/life/pm/"
Q={}
for h in("dev","held"):
    m=pd.read_parquet(D+f"m_{h}.parquet"); q=np.load(D+f"R_{h}.npz"); Q[h]=(m,q)
def show(pat,els=("Pm2","Tc1")):
    for h,(m,q) in Q.items():
        for e in els:
            R=q[e]; z,W,li,amp,err=stat(R,e)
            for i in np.where(m.name.astype(str).str.contains(pat,regex=True)&np.isfinite(R[:,0]).any(1))[0]:
                L=ALL[e]; w=[l[0] if isinstance(l,(tuple,list,np.ndarray)) else l for l in L] if not hasattr(L,"columns") else L.iloc[:,0].tolist(); s=strength(L,5800.); s=s/s.max(); print(m.name.iloc[i],m.id.iloc[i],h,e,"z %.1f snr %.0f"%(z[i,0],m.snr.iloc[i])); print("   "+"  ".join("%.2f[%.2f]:%+.1f(%+.1f)"%(a,b,c,d) for a,b,c,d in zip(w,s,R[i,0],li[i])))
if __name__=="__main__": show(sys.argv[1],sys.argv[2].split(",") if len(sys.argv)>2 else("Pm2","Tc1"))
