"""Goal J step 2 and 3: fake planets. At the place of every real event the same stars are read at all OTHER visits, with the planet put at the same point of the sky; same fit as for the real planet. -> null2.parquet (frozen model of jup_final.py)"""
import sys,glob,numpy as np,pandas as pd,pyarrow.parquet as pq,pyarrow as pa,time
sys.path[:0]=['programs/dynamics'];from jup_fit import *;from scipy.spatial import cKDTree;from jup_final import cols
D='data/dynamics/jup/';st=pd.concat([pd.read_parquet(f,columns=['source_id','ra0','dec0','g','use','chi2']) for f in sorted(glob.glob(D+'ex/*.star'))],ignore_index=True)
T=pa.concat_tables([pq.read_table(f,columns=['sid','jd','th','r','h','sg','q'],memory_map=True) for f in sorted(glob.glob(D+'ex/*.ctrl'))])
o=np.argsort(st.source_id.values);ss=st.source_id.values[o];i=o[np.searchsorted(ss,T['sid'].to_numpy())].astype(np.int32);T=T.drop(['sid']);d={c:T[c].to_numpy() for c in T.column_names};del T
srt=np.argsort(i,kind='stable');b=np.r_[0,np.cumsum(np.bincount(i,minlength=len(st)))];u=triad(st.ra0.values,st.dec0.values)[2];tree=cKDTree(u);good=(st.chi2.values<3)&(st.use.values>=12);print('loaded',len(i),good.mean(),flush=True)
p=pd.read_parquet(D+'passages.parquet');p=p[p.ac.abs()<1.1].sort_values('jd');p['ev']=p.groupby('planet').jd.transform(lambda v:(v.diff()>3).cumsum());E=p[p.ac.abs()<.9].groupby(['planet','ev']);out=[]
for (pl,ev),g in E:
    m=g.iloc[len(g)//2];P=triad(m.ra,m.dec)[2];s=np.array(tree.query_ball_point(P,np.radians(1)));s=s[good[s]];j=np.concatenate([srt[b[a]:b[a+1]] for a in s]);j=j[np.isfinite(d['r'][j])];f=d['q'][j]>>4&1;jd=d['jd'][j];o2=np.lexsort((jd,f));j=j[o2];f=f[o2];jd=jd[o2]
    v=np.cumsum(np.r_[True,(np.diff(jd)>.01)|(np.diff(f)!=0)])
    for a in np.split(np.arange(len(j)),np.flatnonzero(np.diff(v))+1):
        if len(a)<60:continue
        k=j[a];w=i[k];th=d['th'][k].astype(float);t=(jd[a]-jd[a][0])*86400;sg=np.sqrt((d['sg'][k].astype(float)**2+.04**2)*np.clip(st.chi2.values[w],1,3)+d['h'][k]);r=d['r'][k].astype(float)
        mn,qd,ins,bb,al,ac=model(pl,np.full(len(k),m.ra),np.full(len(k),m.dec),np.full(len(k),m.dist),np.full(len(k),m.jd),st.ra0.values[w],st.dec0.values[w],th)
        h=pd.DataFrame(dict(b=bb,main=mn,quad=qd,inst=ins,al=al,ac=ac,g=st.g.values[w]));z=(bb>45)&(abs(ac)>30)
        if z.sum()<40:continue
        M,V,n,c,x2=solve(t[z],np.stack(cols(h),1)[z],r[z],sg[z],ac[z],20.);out.append(dict(planet=pl,ev=ev,jd=jd[a][0],fov=f[a][0],n=n,clip=c,x2=x2,M=M.ravel(),v=V))
    print(pl,ev,len(s),len(out),flush=True)
pd.DataFrame(out).to_parquet(D+'null2.parquet')
