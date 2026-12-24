"""Audit of waste-heat-matched-to-missing-light: which measured heat an artificial cover of true strength R gets, and what the limits are if both sides use the same threshold"""
import sys,io,time;sys.dont_write_bytecode=True;sys.path.insert(0,'nodes/waste-heat-matched-to-missing-light/lib');import heat as F,numpy as np,pandas as pd,requests
from scipy.stats import chi2
N='nodes/waste-heat-matched-to-missing-light/';src=open(N+'verify.py').read();ns={'np':np,'pd':pd,'io':io,'requests':requests,'time':time}
exec(src[src.index('def post'):src.index('A["source"]')],ns)
A=pd.read_parquet(N+'stars.parquet');M=np.load(N+'lib/model.npz');A['source']=(A.xw3>=5)|(A.xw4>=5);A['need']=2.5*np.log10(1+A.R.clip(0).astype(float));hi=A.b.abs()>10;q=A[~A.source&hi];sg=1.48*(q.missing-q.missing.median()).abs().median();A['gap']=(A.missing-A.need)/sg
ids=A[hi].source_id.sample(4000,random_state=11).values.astype('int64');G=ns['gaia'](ids);W=ns['wise'](G);print('Gaia',len(G),'AllWISE',len(W));d=G.merge(W,on='source_id').merge(A[['source_id','teff','mh','missing','b']],on='source_id');d=F.photosphere(d,M);d=F.energy(d);d['source']=(d.xw3>=5)&d.okw3|(d.xw4>=5)&d.okw4;b=d[~d.source];print('stars',len(b),'with both bands',(b.okw3&b.okw4).mean().round(3))
rng=np.random.default_rng(1);det=lambda x:((x.xw3>=5)&x.okw3|(x.xw4>=5)&x.okw4)&((x.missing-x.need)/sg>-2)
print('share found, and share found WITH measured R above the limit of the row');t=[]
for T in(100,130,150,200,300,450,600):
    for R in(.03,.1,.3):x=F.cover(b,R,T);k=det(x);t.append((T,R,k.mean(),(k&(x.R>=R)).mean(),(k&(x.R>=.5*R)).mean(),x.R[k].median()/R,(k&(x.R>=.9*R)).mean()))
print(pd.DataFrame(t,columns=['T','R','found','R_meas>=R','R_meas>=R/2','median R_meas/R','R_meas>=.9R']).round(2).to_string())
n=hi.sum();c=A[A.source&hi&(A.gap>-2)]
for R in(.03,.1,.3):
    e2=min(v[4] for v in t if v[1]==R);e1=min(v[3] for v in t if v[1]==R);k2,k1=(c.R>=R/2).sum(),(c.R>=R).sum();lim=lambda k,e:n*e/(chi2.ppf(.95,2*k+2)/2)
    print(f'R {R}: consistent (measured R above R/2): {k2} candidates, found {e2:.2f}, 1 in {lim(k2,e2):.0f} | measured R above R: {k1}, found {e1:.2f}, 1 in {lim(k1,e1):.0f} | node mixes: 1 in {lim(k1,e2):.0f}')
