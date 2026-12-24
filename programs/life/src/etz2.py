"""Search 7, full version (rules frozen in LOG.md): events inside Earth's transit zone against the expectation from control stars.
usage: etz2.py build | forecast | run     build writes counts per latitude slice and cell; forecast uses control stars only; run opens the zone."""
import sys,glob,os; import numpy as np,pandas as pd,erfa
from multiprocessing import Pool
D="data/life/"; E=np.radians(23.4392911); W0=.266; NC=9*4*4*4*4*2; C0=.8+.19*np.arange(50)
CH=("1 spectra","3 light curves","4 infrared")                                                             # channel 2 follows when search 3 has ended
SL=np.linspace(-11,11,4401)                                                                                # slices of 0.005 deg in latitude scaled to a half width of 0.266
_j=np.arange(-40000.,2100.,50.); _P=np.array([erfa.ltpecl(j) for j in _j])
def unit(ra,dec): a,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def lats(u,plx,eplx):
    """scaled latitudes for zone 1 (plane of the year 2017.5-2d) and zone 2 (plane of 2017.5)"""
    p2=erfa.ltpecl(2017.5); b2=np.degrees(np.arcsin(u@p2)); d=1000/np.where(plx>0,plx,np.nan); ok=(plx/eplx>5)&(d*eplx/plx<58.7); y=np.clip(2017.5-2*d*3.26156,-39999,2099); p=np.stack([np.interp(np.nan_to_num(y),_j,_P[:,i]) for i in range(3)],1); p/=np.linalg.norm(p,axis=1)[:,None]
    b1=np.where(ok,np.degrees(np.arcsin((u*p).sum(1))),np.nan); lon=np.arctan2(u[:,1]*np.cos(E)+u[:,2]*np.sin(E),u[:,0]); r=.99972/(1+.016705*np.cos(lon-np.radians(102.95))); h=np.degrees(np.arcsin(.00465047/r)); return b1*W0/h,b2*W0/h,d
def cells(g,c,n,b,l,x):
    i=np.clip(np.nan_to_num(g,nan=16)-8,0,8).astype(int); j=np.digitize(np.nan_to_num(c,nan=1.2),[.7,1.,1.4]); v=np.digitize(n,VQ); q=np.digitize(np.abs(b),[5,15,30]); o=(np.asarray(l)//90).astype(int)%4; return ((((i*4+j)*4+v)*4+q)*4+o)*2+(x>0)
VQ=[42,55,68]
def mem(s,e):
    """membership of s in the sorted array e"""
    i=np.minimum(np.searchsorted(e,s),len(e)-1); return e[i]==s
def one(f):
    d=pd.read_parquet(f); x1,x2,dist=lats(unit(d.ra.values,d.dec.values),d.parallax.values.astype(float),d.parallax_error.values.astype(float)); c=cells(d.phot_g_mean_mag.values,d.bp_rp.values,d.phot_g_n_obs.values/9,d.b.values,d.l.values,x2); s=d.source_id.values; out=[]
    m=[(d.rvs_spec_sig_to_noise.notna().values,EV["1"],EV["1d"]),(None,EV["3"],EV["3d"]),(None,EV["4"],None)]; m[1]=(mem(s,EV["3n"]),)+m[1][1:]; m[2]=(mem(s,EV["4n"]),)+m[2][1:]
    for den,a,b in m:
        for x in(x1,x2):
            k=den&(np.abs(x)<10.99); i=np.digitize(x[k],SL)-1; key=i.astype(np.int64)*NC+c[k]; sk=s[k]; out.append([np.unique(key,return_counts=True)]+[np.unique(key[mem(sk,e)],return_counts=True) if e is not None else (np.zeros(0,np.int64),np.zeros(0,int)) for e in(a,b)])
    z=(np.abs(x1)<W0)|(np.abs(x2)<W0); return out,pd.DataFrame(dict(source_id=s[z],x1=x1[z],x2=x2[z],d=dist[z],g=d.phot_g_mean_mag.values[z],spec=m[0][0][z],lc=m[1][0][z],ir=m[2][0][z]))
def load():
    global EV; e=pd.read_parquet(D+"etz_ev1.parquet",columns=["source_id","sgn"]); f=pd.read_parquet(D+"etzflash.parquet",columns=["source_id","pairs","flash","fade"]); f=f[f.pairs>0].sort_values("source_id"); h=pd.read_parquet("nodes/waste-heat-matched-to-missing-light/stars.parquet",columns=["source_id","xw3","xw4"]); u=lambda x:np.unique(np.asarray(x,np.int64))
    EV={"1":u(e.source_id[e.sgn>0]),"1d":u(e.source_id[e.sgn<0]),"3n":f.source_id.values.astype(np.int64),"3":u(f.source_id[f.flash>0]),"3d":u(f.source_id[f.fade>0]),"4n":u(h.source_id),"4":u(h.source_id[(h.xw3>=5)|(h.xw4>=5)])}
def build():
    load(); F=sorted(glob.glob(D+"etz/*.parquet")); T=np.zeros((3,2,3,len(SL),NC),np.int32); Z=[]
    with Pool(3) as p:
        for i,(o,z) in enumerate(p.imap_unordered(one,F,chunksize=4)):
            Z.append(z)
            for j,r in enumerate(o):
                for q,(k,n) in enumerate(r): T[j//2,j%2,q].ravel()[k]+=n.astype(np.int32)
            if i%300==0: print(i,len(F),flush=True)
    np.savez_compressed(D+"etz2.npz",T=T); pd.concat(Z).to_parquet(D+"etz_zone.parquet"); print("done")
def fit(N,K,it=60):
    """Poisson rate as a product of factors for magnitude, colour, visits, |b|, l quadrant and hemisphere"""
    sh=(9,4,4,4,4,2); N=N.reshape(sh).astype(float); K=K.reshape(sh).astype(float); r=np.full(sh,K.sum()/max(N.sum(),1))
    for _ in range(it):
        for a in range(6):
            ax=tuple(b for b in range(6) if b!=a); f=(K.sum(ax)+1e-3)/((N*r).sum(ax)+1e-3); r=r*f.reshape([-1 if b==a else 1 for b in range(6)])
    return r.ravel()
def sel(lo,hi): m=(SL+.0025); return (m>lo)&(m<hi)
def stat(T,opened):
    N,K=T[0],T[1]; m=SL+.0025; con=(np.abs(m)>.8)&(np.abs(m)<10.3); r=fit(N[con].sum(0),K[con].sum(0)); ex=lambda k:float(N[k].sum(0)@r); ob=lambda k:int(K[k].sum()); z=[]
    for c in C0:
        for s in(1,-1): k=np.abs(m-s*c)<W0; e=ex(k); z.append((ob(k)-e)/np.sqrt(max(e,1e-9)))
    z=np.array(z); phi=max(1,np.mean(z**2)); k=np.abs(m)<W0; rim=(np.abs(m)>=W0)&(np.abs(m)<.8); o=dict(stars=int(N[k].sum()),expected=round(ex(k),1),phi=round(phi,2),worst_false=round(float(z.max()/np.sqrt(phi)),1),needed_excess=round(4.2*np.sqrt(ex(k)*phi),1))
    if opened: e=ex(k); er=ex(rim); o.update(observed=ob(k),z=round((ob(k)-e)/np.sqrt(e*phi),2),rim=ob(rim),rim_expected=round(er,1),rim_z=round((ob(rim)-er)/np.sqrt(er*phi),2))
    return o
def table(opened):
    T=np.load(D+"etz2.npz")["T"]; R=[]
    for c in range(3):
        for z in range(2):
            for q,nm in((1,"signal"),(2,"null")):
                if T[c,z,q].sum()==0: continue
                R.append(dict(channel=CH[c],zone="Z%d"%(z+1),kind=nm,**stat(T[c,z][[0,q]],opened)))
    R=pd.DataFrame(R); print(R.to_string(index=False)); R.to_csv(D+("etz2_result.csv" if opened else "etz2_forecast.csv"),index=False)
if __name__=="__main__":
    a=sys.argv[1]
    if a=="build": build()
    elif a=="forecast":
        table(False); z=pd.read_parquet(D+"etz_zone.parquet"); p=pd.read_parquet(D+"power.parquet",columns=["source_id","Pw"]); z=z.merge(p.drop_duplicates("source_id"),on="source_id",how="left"); rows=[]
        for n,k in(("Z1",np.abs(z.x1)<W0),("Z2",np.abs(z.x2)<W0)):
            for lo,hi in((0,25),(25,50),(50,100),(100,200),(200,500),(500,1000)):
                q=z[k&(z.d>=lo)&(z.d<hi)]; rows.append((n,lo,hi,len(q),int(q.spec.sum()),int(q.lc.sum()),int(q.ir.sum()),*(np.nanpercentile(q.Pw/1e6,[50,90]).round(3) if q.Pw.notna().any() else (np.nan,)*2)))
        print(pd.DataFrame(rows,columns=["zone","from_pc","to_pc","stars","with_spectrum","light_curve","infrared","laser_MW_median","laser_MW_90pc"]).to_string(index=False)); print("both zones",int(((np.abs(z.x1)<W0)&(np.abs(z.x2)<W0)).sum()))
    else: table(True)
