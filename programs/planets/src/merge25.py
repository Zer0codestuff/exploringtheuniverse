"""b25f + b25m -> out/b25k.parquet with published solutions, CNS5 names, HGCA anomaly, RV counts"""
import sys; sys.path.insert(0, 'programs/planets/src'); import pandas as pd, numpy as np; from show import known
O = 'programs/planets/out/'
R = pd.concat([pd.read_parquet(O + 'b25f.parquet'), pd.read_parquet(O + 'b25m.parquet')], ignore_index=True).drop_duplicates('sid'); K = known(); R['known'] = [' | '.join(K.get(int(s), []))[:90] for s in R.sid]
n = pd.read_parquet(O + 'names.parquet'); R['gj'] = R.sid.map(n.gj); R['carm'] = R.sid.map(n.carm); h = pd.read_parquet(O + 'hg.parquet'); R['hgchi'] = R.sid.map(h.chi4[~h.index.duplicated()]); r = pd.read_parquet(O + 'rvset.parquet').groupby('sid').size(); R['nrv'] = R.sid.map(r).fillna(0).astype(int)
R.to_parquet(O + 'b25k.parquet'); print(len(R))
