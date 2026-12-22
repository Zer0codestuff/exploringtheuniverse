"""Station noise from single observations inside the Gaia window (orbit known to a few mas there)."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from joint import *
import kick
from fm import refmass
TT=setup(); T,T2,L,ref,G=TT; rec=np.load('data/solarsystem/fit/b00.npz')['rec']; k=np.flatnonzero((rec[:,3]>30)&(rec[:,1]>0)&(rec[:,6]>13.5)&(rec[:,7]<2)&(rec[:,4]<3.6)); k=np.random.default_rng(3).choice(k,700,replace=False); w=rec[k]; O=[]
for s,m,q in objects(0,ids=[int(a) for a in w[:,0]]):
    r=w[w[:,0]==s][0]; o=mk(T.eph,q); d=G.get(int(r[1])); a=joint(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T2,L,G,d,agg=False,force8=True); tu,st,GR,GP,_=a[8]; g=(tu>o.t[0]-30)&(tu<o.t[-1]+30)
    O.append(pd.DataFrame(dict(num=int(r[1]),t=tu[g],st=st[g],x=GR[g,0],y=GR[g,1],cat=d['cat'][g].astype(str),mag=d['mag'][g],dec=d['de'][g]/1e3/3600,sp=GP[g,0,6]*1e-13)))
d=pd.concat(O); d['st']=d.st.map(uncode); d.to_parquet('data/solarsystem/cat/stcal.parquet'); print(len(d))
