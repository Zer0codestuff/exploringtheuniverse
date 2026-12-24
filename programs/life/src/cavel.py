"""True velocity of the calcium emission in the 1,124 stars of the class "calcium triplet at another velocity": search on the spectrum itself (local continuum, no star model).
Z(v) = sum of the matched filter over Ca II 850.04, 854.44, 866.45 nm / sqrt 3 for v from -1200 to 1200 km/s (barycentric); same for the hydrogen lines (Paschen 13 to 17) and for calcium in absorption."""
import numpy as np,pandas as pd,rvsio as R
from linefind import K
C=299792.458;CA=np.array([850.0354,854.4437,866.4521]);PA=np.array([846.959,850.484,854.772,860.076,866.740]);G={w:K[w].astype(float) for w in(1,2,3)}
d=pd.read_parquet(R.D+"l1c.parquet");c=d[(d.cls=="calcium triplet at another velocity")&(d.sgn>0)].drop_duplicates("source_id");V=np.arange(-1200,1200.1,4);o=[]
def mf(f,e,g):
    ok=np.isfinite(f)&np.isfinite(e)&(e>0);x=np.where(ok,f,np.nan);n=len(x);W=np.lib.stride_tricks.sliding_window_view(np.pad(x,60,constant_values=np.nan),121).copy();W[:,48:73]=np.nan
    with np.errstate(all="ignore"): b=np.nanmedian(W,1)
    b=np.where(np.isfinite(b),b,np.nanmedian(x));w=np.where(ok,1/np.where(ok,e,1)**2,0);r=np.where(ok,x-b,0);return np.convolve(r*w,g[::-1],"same")/np.sqrt(np.maximum(np.convolve(w,g[::-1]**2,"same"),1e-30))
for f,q in c.groupby("file"):
    z=np.load(R.D+"out/spec/"+f+".npz");ix={int(s):i for i,s in enumerate(z["id"])}
    for r in q.itertuples():
        if r.source_id not in ix: continue
        F,E=z["f"][ix[r.source_id]].astype(float),np.abs(z["e"][ix[r.source_id]].astype(float));best=(-99,)
        rv=r.rv if np.isfinite(r.rv) else 0.;WLb=(846+.025*np.arange(R.NB))*(1+rv/C)
        for w in(1,3):
            S=mf(F,E,G[w]);at=lambda L:np.array([np.interp(L*(1+v/C),WLb,S,left=np.nan,right=np.nan) for v in V])
            A=at(CA);P=at(PA);za=np.where(np.isfinite(A).sum(1)>=2,np.nansum(A,1)/np.sqrt(np.isfinite(A).sum(1).clip(1)),-99);zp=np.where(np.isfinite(P).sum(1)>=3,np.nansum(P,1)/np.sqrt(np.isfinite(P).sum(1).clip(1)),-99);i,j,k=za.argmax(),zp.argmax(),np.where(za>-99,za,99).argmin()
            if za[i]>best[0]: best=(za[i],V[i],np.sort(A[i])[0 if np.isfinite(A[i]).all() else 0],np.isfinite(A[i]).sum(),zp[j],V[j],za[k],V[k],w)
        o.append((r.source_id,r.file,r.rv,r.vtri,r.ztri,r.teff,r.sn,r.grvs,r.flag,*best))
o=pd.DataFrame(o,columns="source_id file rv vtri ztri teff sn grvs flag zca vca weakest nl zpa vpa zabs vabs w".split());o["dv"]=o.vca-o.rv;o.to_parquet(R.D+"cavel.parquet");print(len(c),len(o))
# table for the laser node: clear emission in all three lines, stronger than any triplet in absorption and than the hydrogen lines, same velocity (30 km/s) as from the peaks after removal of the star, more than 50 km/s from the published velocity
p=~((o.teff==0)&(o.rv==0));k=p&(o.zca>8)&(o.weakest>3)&(o.zca>1.5*o.zabs.abs())&(o.zca>o.zpa)&((o.vca-o.vtri).abs()<30)&(o.dv.abs()>50)
t=o[k].sort_values("source_id")[["source_id","file","rv","vca","dv","zca","weakest","grvs","sn"]].round(1);t.columns=["source_id","file","published_velocity","calcium_velocity","difference","strength","weakest_line","grvs","sn"];t.to_csv("nodes/laser-lines-250-million-stars/calcium_velocities.csv",index=False);print(len(t),[(x,int((t.difference.abs()>x).sum())) for x in(100,200,400,600)])
