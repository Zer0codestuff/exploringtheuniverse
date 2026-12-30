"""Second stage on the REAL asteroids: every belt object of the census that failed a quality cut (and every object of joint/ or rep/ with a ground miss above 3 arcsec that the repair loop left) refitted with the sideways force in the model before outliers are cut. stage2.py -> data/solarsystem/hc/stage2.csv"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,jlib as J,e2e_force as X; from final import load
c,g,K=load(); q=c[c.mb&~c.good]; R=[]; print('belt objects that fail a cut',len(q),q.rep.value_counts().to_dict(),flush=True)
for (b,rep),z in q.groupby(['bin','rep']):
    J.JD='data/solarsystem/joint/' if rep==0 else 'data/solarsystem/rep/'; B=J.Bin(int(b)); num=B.rec[:,1].astype(int); has=np.diff(B.a)>0; pos={n:i for i,n in enumerate(num) if has[i]}
    for r in z.itertuples():
        try: o=X.fitA(B.get(pos[r.num]))
        except Exception as e: o=dict(why=repr(e)[:50])
        R.append(dict(num=r.num,a=r.a,e=r.e,H=r.H,rep=rep,z1=r.A2s/r.eA2s/K['A2'],f=r.f,nG=r.nG,ngp=r.ngp,ngdrop=r.ngdrop,**o))
    del B
d=pd.DataFrame(R); d.to_csv('data/solarsystem/hc/stage2.csv',index=False,float_format='%.5g'); print(len(d),'pass the cuts now',(d.good2==True).sum(),'|z2|>6.5',(d.z2.abs()>6.5).sum()); print(d[d.z2.abs()>5].sort_values('z2').round(3).to_string())
