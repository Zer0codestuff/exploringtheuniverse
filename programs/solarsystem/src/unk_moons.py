"""Misnamed sources without another asteroid at the place: how far from the planets, and which moon is there? (JPL positions seen from Gaia)"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_comet as K,ephem as E,time; D='data/solarsystem/unk/'
P=('Mercury','Venus','Earth','Moon','Mars','Jupiter','Saturn','Uranus','Neptune','Pluto'); M={'Mars':[401,402,499],'Jupiter':[501,502,503,504,505,506,507,508,509,510,511,512,513,514,515,516],'Saturn':list(range(601,619)),'Uranus':list(range(701,728)),'Neptune':list(range(801,815)),'Pluto':[901,999]}
def main():
    s=pd.read_csv(D+'names_hz.csv').set_index('source_id'); s=s[(s.wrong|s.ownok)&s.own.isna()]; o=pd.read_parquet(D+'unnum.parquet').dropna(subset=['ra']); g=o[o.source_id.isin(s.index)].sort_values('epoch').groupby('source_id').first(); S,pl=E.Eph(ast=False).planets(g.epoch.values); G=g[['x_gaia','y_gaia','z_gaia']].values; a,b=np.radians(g.ra.values),np.radians(g.dec.values); u=np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]; R=[]; ns=o.groupby('source_id').size()
    for i,(sid,r) in enumerate(g.iterrows()):
        v=pl[:,:,i]-G[i]; v/=np.linalg.norm(v,axis=1)[:,None]; z=np.degrees(np.arccos(np.clip(v@u[i],-1,1)))*3600; j=z[4:].argmin()+4; q=dict(sid=sid,named=s.denomination[sid],nobs=int(ns[sid]),G=r.g_mag,planet=P[j],sep=z[j]); best=None
        if z[j]<4*3600 and P[j] in M:
            for m in M[P[j]]:
                h,e=K.horizons(str(m),[r.epoch+K.JD]); time.sleep(.1)
                if not h: continue
                f=[x for x in h[0] if x and x not in('*','m','C','N','A')]; d=np.hypot((float(f[1])-r.ra)*np.cos(b[i]),float(f[2])-r.dec)*3600; 
                if best is None or d<best[0]: best=(d,m,f[3])
            if best: q.update(moon=best[1],moonsep=best[0],moonV=best[2])
        R.append(q); print(q,flush=True)
    d=pd.DataFrame(R); d.to_csv(D+'names_moons.csv',index=False); print('near a planet (4 deg)',(d.sep<4*3600).sum(),'of',len(d),'on a moon within 1 arcsec',(d.moonsep<1).sum())
main()
