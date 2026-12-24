"""Audit of dark-matter-not-billion-sun-black-holes: losses of real tight pairs in the two start lists"""
import pandas as pd,numpy as np,sys;sys.argv=['x']
from scipy.stats import beta
Q='data/lensing/qso/';N='nodes/dark-matter-not-billion-sun-black-holes/';S=pd.read_parquet(Q+'S.parquet');W=pd.read_parquet(Q+'wide.parquet').set_index('source_id');P=pd.read_csv(N+'pairs.csv')
F=pd.read_csv(N+'data/spectroscopic_flagged.csv');print(F.columns.tolist(),len(F))
a='ipd_gof_harmonic_amplitude';S['plxok']=~(S.parallax>=4*S.parallax_error);S['pmok']=~(np.hypot(S.pmra,S.pmdec)>=3)
print('ordinary S: parallax ok %.4f motion ok %.4f, null parallax %.4f'%(S.plxok.mean(),S.pmok.mean(),S.parallax.isna().mean()))
x=S[S.source_id.isin(F.source_id)].merge(F[['source_id']+[c for c in F.columns if c not in S.columns]],on='source_id',how='left');x['inW']=x.source_id.isin(W.index);x['pq']=x.source_id.map(W.classprob_dsc_combmod_quasar)
pr=x[(x.pair>150)&(x.pair-x.blur>50)&(x.rchi<2)];print('S flagged with a good pair fit, any separation',len(pr))
c=[k for k in('name','G','sep_y','sep','fit_f','f','parallax','parallax_error','pmra','pmdec','ruwe','inW','pq','plxok','pmok') if k in pr];pr=pr.copy();pr['counted']=pr.source_id.map(P.set_index('source_id').counted);print(pr[c+['counted']].round(2).to_string())
