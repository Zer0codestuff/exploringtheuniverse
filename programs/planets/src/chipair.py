"""Does the per-transit scatter ratio (median chi over singles of similar G) separate known pairs from singles? """
import pandas as pd, numpy as np
O='programs/planets/out/'; R=pd.read_parquet(O+'hamp2.parquet'); b=pd.read_parquet(O+'b25k.parquet').drop_duplicates('sid').set_index('sid')
S=R.join(b[(b.C>1.9)&(b.lfap>-2)&(b.rms1<2.2*b.se)][['G','M']],how='inner')
P=pd.concat([pd.read_parquet('data/planets/pairs/gaia_dr4_pairs_c85a558/catalogue/'+f,columns=['source_id','g','bp_rp','rho','dG','cls']) for f in ('gaia_pairs.parquet','gaia_pairs_control.parquet')]).drop_duplicates('source_id').set_index('source_id'); q=R.join(P[(P.cls=='pair')&(P.dG<1.5)&(P.bp_rp>1.7)],how='inner')
f=lambda g:S[(S.G-g).abs()<.6].med.median(); s=S.med/[f(g) for g in S.G]; q['ratio']=q.med/[f(g) for g in q.g]
print('singles ratio pct 5/50/95/99',s.quantile([.05,.5,.95,.99]).round(2).tolist()); print('pairs',len(q),'ratio pct 0/10/25/50',q.ratio.quantile([0,.1,.25,.5]).round(2).tolist(),'fraction above singles 95%',(q.ratio>s.quantile(.95)).mean().round(2)); print(q.sort_values('rho')[['g','rho','dG','A','ratio']].round(2).to_string())
