"""White dwarf planet limits: effective number of stars and 95% upper limits, a 1 to 5 au. Threshold S > 22, S_acc > 15."""
import sys; sys.path.insert(0, 'programs/planets/src'); import pandas as pd, numpy as np
O = 'programs/planets/out/'; I = pd.read_parquet(O + 'wd_inj.parquet'); a = pd.concat([pd.read_parquet(O + f) for f in ('bwd.parquet', 'bwdf.parquet')]).drop_duplicates('sid'); a['mj'] = a.m / 317.83; n = I.sid.nunique(); I['ok'] = (I.S > 22) & (I.Sacc > 15); print('white dwarfs searched', len(a), 'quiet and injected', n, 'within 20 pc', I[I.plx > 50].sid.nunique(), 'within 13 pc', I[I.plx > 77].sid.nunique())
for lab, k in (('all', I.plx > 0), ('d < 20 pc', I.plx > 50), ('d < 13 pc', I.plx > 77)):
    for lo, hi in ((.3, 1), (1, 3), (3, 13), (1, 13)): q = I[k & I.sep.between(1, 5) & I.m.between(lo, hi)]; c = q.ok.mean(); N = q.sid.nunique(); print('%-10s %4.1f-%2d M_J, 1-5 au: completeness %.2f, effective stars %.0f, 95%% limit %.1f%%' % (lab, lo, hi, c, c * I[k].sid.nunique(), 100 * 3.0 / (c * I[k].sid.nunique() + 1e-9)))
k = (a.S > 22) & (a.S_acc > 15); print(a[k & (a.mj < 40)][['sid', 'G', 'plx', 'S', 'S_acc', 'P', 'mj']].round(2).to_string())
