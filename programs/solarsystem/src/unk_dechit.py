"""DECam, 90Prime, Mosaic3 images that contain the places allowed for each unmatched Gaia track within W days, and all images of the linked objects A to G. -> decam/hits_tracks.csv, decam/hits_objects.csv. unk_dechit.py W"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_link as L,unk_orb as U,unk_itf as I,unk_fit as F,unk_ztf as Z; D='data/solarsystem/unk/'; W=float(sys.argv[1]); d=pd.read_parquet(D+'decam/list.parquet'); d=d[d.ra_center.notna()].sort_values('t').reset_index(drop=True); c=L.uv(d.ra_center.values,d.dec_center.values); fov=d.instrument.map(dict(decam=1.05)).fillna(.6).values; tt=d.t.values
r=pd.read_csv(D+'class.csv'); r=r[~r.known&~r.source_id.isin([-4162401559,-4163320937])]; out=[]
for x in r.itertuples():
    g=F.load([x.source_id]); Y,te,kind,ns=I.samples(g); a=U.elem(Y); ok=((a.a>.6)&(a.a<6)&(a.e<.9)).values; Y=Y[ok]
    if len(Y)>300: Y=Y[np.random.default_rng(0).choice(len(Y),300,replace=False)]
    tb=float(L.E.tcb2tdb(np.array([te]))[0]); k=np.arange(*np.searchsorted(tt,[te-W,te+W])); u0=L.uv(g.ra.values[:1],g.dec.values[:1])[0]; k=k[(c[k]@u0)>np.cos(np.radians(2+.6*W))]
    if not len(k): continue
    ob=np.array([L.Q.planets(t)[3]-L.Q.planets(t)[0] for t in tt[k]]); P=U.pred(Y,tt[k],tb,ob); s=np.einsum('nmk,mk->nm',P,c[k]); inn=(s>np.cos(np.radians(fov[k]))).mean(0); m=P.mean(0); sp=np.degrees(np.sqrt(((P-m)**2).sum(2).mean(0)))
    for q in np.flatnonzero(inn>.1): e=d.iloc[k[q]]; out.append(dict(source_id=x.source_id,G=x.G,H=x.H50,dt=e.t-te,frac=inn[q],spread_deg=sp[q],filt=str(e.ifilter)[:2],exp=e.exposure,inst=e.instrument,md5=e.md5sum,file=e.archive_filename.split('/')[-1],t=e.t,rac=e.ra_center,decc=e.dec_center))
o=pd.DataFrame(out); o.to_csv(D+'decam/hits_tracks.csv',index=False)
if len(o): print(o.groupby('source_id').agg(G=('G','first'),H=('H','first'),n=('dt','size'),near=('dt',lambda v:v.iloc[v.abs().argmin()]),spread=('spread_deg','min'),frac=('frac','max'),f=('filt',lambda v:''.join(sorted(set(x[0] for x in v)))),emax=('exp','max')).round(2).to_string())
R=[]
for n in 'ABCDEFG':
    s=Z.load(n); H=Z.Hmag(s); T=np.arange(tt.min()-1,tt.max()+2,1.); ra,de,rr,RR,al,sg,el=Z.eph(s,T); u=L.uv(ra,de); w=np.stack([np.interp(tt,T,u[:,j]) for j in range(3)],1); w/=np.linalg.norm(w,axis=1)[:,None]; G=np.interp(tt,T,H+5*np.log10(rr*RR)+Z.phase(al)); k=np.flatnonzero(((w*c).sum(1)>np.cos(np.radians(fov)))&(G<23)); z=d.iloc[k].assign(name=n,G=G[k],sig=np.interp(tt[k],T,sg),sep=np.degrees(np.arccos(np.clip((w[k]*c[k]).sum(1),-1,1)))); R.append(z); print(n,len(z),z.G.min() if len(z) else '')
pd.concat(R).to_csv(D+'decam/hits_objects.csv',index=False)
