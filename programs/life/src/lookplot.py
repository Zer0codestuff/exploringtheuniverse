"""Plot the combined spectrum of listed lines: lookplot.py out.png id:bin ...  Black: spectrum, red: fitted star, below: residual in sigma (3-bin filter). Dotted: line."""
import sys,glob,numpy as np,pandas as pd,rvsio as R,linefind as L,matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
c=pd.read_parquet(R.D+"l1v.parquet"); it=[tuple(map(int,a.split(":"))) for a in sys.argv[2:]]; Q=L.basis(40); f,ax=plt.subplots(len(it),1,figsize=(17,2.6*len(it)),squeeze=False)
for a,(i,j) in zip(ax[:,0],it):
    r=c[(c.source_id==i)].iloc[0]; z=np.load(R.D+"out/spec/"+r.file+".npz"); k=int(np.where(z["id"]==i)[0][0]); F,E,N=z["f"][k:k+1],z["e"][k:k+1],z["n"][k:k+1]
    s,w,ok,m,co,sn,err=L.residual(F,E,N,np.array([r.nccd]),Q); S,_=L.stat(s,w); md=np.nanmedian(F); sc=np.nanmedian(E)/md; G=np.convolve(np.where(np.isfinite(F[0]),F[0],md),np.ones(3)/3,"same") if sn[0]<30 else F[0]
    a.plot(R.WL,G/md,"k",lw=.7); a.plot(R.WL,m[0]/md,"r",lw=.7); b=a.twinx(); b.plot(R.WL,S[1,0],lw=.6,color="tab:blue"); b.set_ylim(-10,40); a.axvline(846+.025*j,ls=":",color="green"); lo,hi=np.nanpercentile(G/md,[.5,99.8]); a.set_ylim(lo-(hi-lo)*.8,hi+(hi-lo)*.1); a.set_title(f"{i} wl {846+.025*j:.2f} teff {r.teff:.0f} rv {r.rv:.0f} S/N {sn[0]:.0f} G_RVS {r.grvs:.1f} n {r.nccd}",fontsize=9); a.set_xlim(846,870)
plt.tight_layout(); plt.savefig(sys.argv[1],dpi=55)
