"""Plot stored combined spectra (barycentric wavelengths) of given sources: specplot.py out.png id id ..."""
import sys,glob,numpy as np,pandas as pd,rvsio as R,natural as N, linefind as L
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def load(ids):
    d=pd.concat([pd.read_parquet(f,columns=["source_id","rv","grvs","teff"]).drop_duplicates("source_id").assign(b=f.split("/")[-1][:-8]) for f in glob.glob(R.D+"out/peak/*.parquet")]) if not hasattr(load,"d") else load.d
    load.d=d; o={}
    for i in ids:
        x=d[d.source_id==i]
        if not len(x): continue
        z=np.load(R.D+"out/spec/"+x.b.iloc[0]+".npz"); k=np.nonzero(z["id"]==i)[0]
        if len(k): o[i]=(z["f"][k[0]],z["e"][k[0]],x.iloc[0])
    return o
if __name__=="__main__":
    ids=[int(i) for i in sys.argv[2:]]; o=load(ids)
    fig,ax=plt.subplots(len(o),1,figsize=(17,2.3*len(o)),squeeze=False)
    for a,(i,(f,e,x)) in zip(ax[:,0],o.items()):
        w=R.WL*(1+x.rv/R.CC); a.plot(w,f,lw=.7); a.plot(w,e,lw=.5,color="orange"); a.set_title(f"{i} rv {x.rv:.0f} grvs {x.grvs:.1f} teff {x.teff:.0f}",fontsize=8)
        lo,hi=np.nanpercentile(f,[.3,99.95]); a.set_ylim(min(lo,0) if lo<.5 else lo,hi*1.05); a.margins(x=0)
        for v,k in N.LINES:
            if k in("CaII","Pa","NI","fFeII","fClII"): a.axvline(v,color=dict(CaII="r",Pa="b",NI="g",fFeII="m",fClII="c")[k],lw=.4)
    plt.tight_layout(); plt.savefig(sys.argv[1],dpi=55)
