import sys; sys.path.insert(0,"programs/life/src"); from discimg import *
d=pd.read_parquet("data/life/dusty/null.parquet"); L=lambda s:(lambda z:z["f"].astype(float))(np.load(f"{R.OUT}/{s}.npz"))
ok=[os.path.exists(f"{R.OUT}/{s}.npz") for s in d.source_id]; d=d[ok].reset_index(drop=True); I=np.array([L(s) for s in d.source_id]); fl=1.0*10**(-.4*(d.phot_g_mean_mag.values-12.978186))*114343.6; J=I/fl[:,None,None]; u=np.c_[np.cos(np.radians(d.dec))*np.cos(np.radians(d.ra)),np.cos(np.radians(d.dec))*np.sin(np.radians(d.ra)),np.sin(np.radians(d.dec))]; me=int(np.where(d.source_id==S)[0][0]) if (d.source_id==S).any() else None; print(len(d),"star index",me)
out=[]; c0=d.bp_rp.values; g0=d.phot_g_mean_mag.values; Z=np.zeros((len(d),102,102),np.float32)
for i in range(len(d)):
    w=np.degrees(np.arccos(np.clip(u@u[i],-1,1)))/3+np.abs(c0-c0[i])/.25+np.abs(g0-g0[i])/.05; w[i]=99; k=np.argsort(w)[:40]; m=np.nanmedian(J[k],0); D=J[i]-m; Z[i]=D; c=quad(D,1.); q=np.hypot((c[0]-c[1])/2,c[2]); out.append((q,np.degrees(np.arctan2(c[2],(c[0]-c[1])/2))/2%180,c[0]+c[1],np.nansum(D[(r>90)&(r<200)])*1e3,c[3]))
o=pd.DataFrame(out,columns="quad pa trace ring left".split()); o["maj"]=o.trace/2+o.quad; o["mino"]=o.trace/2-o.quad; d=pd.concat([d,o],axis=1); d.to_parquet("data/life/dusty/discstat.parquet"); np.save("data/life/dusty/starres.npy",Z[me]); print(d.loc[me].to_string()); n=d.drop(me)
for c in("quad","maj","ring","trace"): print(c,"star %.2f"%d[c][me],"null 50 90 99 99.9 100%",n[c].quantile([.5,.9,.99,.999,1]).round(2).tolist(),"above",(n[c]>=d[c][me]).sum())
print("null quad quantiles",n.quad.quantile([.5,.9,.99,.999,1]).round(2).tolist(),"above star",(n.quad>=d.quad[me]).sum()); print("null ring (per mille)",n.ring.quantile([.5,.9,.99,.999,1]).round(2).tolist(),"above",(n.ring>=d.ring[me]).sum()); print(d.sort_values("maj",ascending=False).head(14)[["source_id","phot_g_mean_mag","bp_rp","ruwe","r","quad","pa","trace","ring","maj","mino"]].round(2).to_string())
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
f,a=plt.subplots(2,6,figsize=(18,6.4)); top=[me]+[i for i in d.sort_values("maj",ascending=False).index if i!=me][:11]
for x,i in zip(a.flat,top): x.imshow(Z[i][30:72,30:72]*1e3,origin="lower",vmin=-.03,vmax=.03,cmap="RdBu_r",extent=[-.63,.63,-.63,.63]); x.set_title(f"{str(d.source_id[i])[-8:]} maj={d.maj[i]:.1f} ruwe {d.ruwe[i]:.2f}",fontsize=8)
f.tight_layout(); f.savefig("data/life/dusty/disc.png",dpi=60)
