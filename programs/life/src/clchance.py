"""Dusty star, test 3: velocity of 150 random K dwarfs (4,000 to 4,600 K, 85 to 120 pc, |b| > 20 degrees like the dusty star) against the peak of the 21 cm line at their place."""
import sys,numpy as np,pandas as pd; sys.path.insert(0,"programs/life/src"); from clhi import hi,D
from astropy.coordinates import SkyCoord
r=SkyCoord(270.96,30.,unit="deg").galactic; S=20*np.array([np.cos(r.b.rad)*np.cos(r.l.rad),np.cos(r.b.rad)*np.sin(r.l.rad),np.sin(r.b.rad)])
def vlsr(l,b,v): l,b=np.radians(l),np.radians(b); return v+S[0]*np.cos(b)*np.cos(l)+S[1]*np.cos(b)*np.sin(l)+S[2]*np.sin(b)
if __name__=="__main__":
    d=pd.read_parquet("data/life/heat_all.parquet"); d=d[d.teff.between(4000,4600)&d.dist.between(85,120)&(d.b.abs()>20)&d.radial_velocity.notna()]; print(len(d),flush=True); d["vl"]=vlsr(d.l,d.b,d.radial_velocity); s=d.sample(150,random_state=7); o=[]
    for q in s.itertuples():
        try: h=hi(q.ra,q.dec)
        except Exception as e: print(repr(e)[:80],flush=True); continue
        if not h: continue
        k=[x for x in h if "EBHIS" in x and np.nanmax(h[x][:,1])>1] or [x for x in h if "GASS" in x and np.nanmax(h[x][:,1])>1] or [x for x in h if "LAB" in x]; v=h[k[0]]; v=v[np.abs(v[:,0])<40]; i=np.argmax(v[:,1]); o.append(dict(source_id=q.source_id,l=q.l,b=q.b,dist=q.dist,vl=q.vl,vgas=v[i,0],tb=v[i,1])); 
        if len(o)%25==0: print(len(o),flush=True)
    o=pd.DataFrame(o); o.to_csv(D+"chance.csv",index=False); dv=(o.vl-o.vgas).abs(); print("stars",len(o),"|dv|<3.6:",(dv<3.6).sum(),"<1.5:",(dv<1.5).sum(),"median |dv|",dv.median(),"gas",o.vgas.describe().to_dict()); a=d.vl; print("all",len(a),"|v-2.4|<1.2",((a-2.4).abs()<1.2).mean(),"|v-0|<3.6",(a.abs()<3.6).mean()); print("DONE")
