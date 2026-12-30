"""halorate.py with the repairs: chance test on the injections (fix_halo.parquet) and only searchable stars in the denominator. usage: halofix.py old|test|both [dM|dM2]"""
import sys, pandas as pd; md = sys.argv[1]; s = open('programs/planets/src/halorate.py').read(); sys.argv = ['x'] + sys.argv[2:]
if md != 'old':
    s = s.replace("i = pd.read_parquet(O + 'halo_inj.parquet').merge(", "f_ = pd.read_parquet('data/planets/cj/fix_halo.parquet'); f_ = f_[~f_.bad.astype(bool)].set_index('k'); print('repeated', len(f_), 'same', f_.same.mean()); i0 = pd.read_parquet(O + 'halo_inj.parquet').reset_index(drop=True); i0['okn'] = (f_.lfn.reindex(i0.index) < -3); i0 = i0[i0.index.isin(f_.index)]; i = i0.merge(")
    s = s.replace("i['det'] = (i.S > 22) & (i.Sacc > 15) &", "i['det'] = i.okn & (i.S > 22) & (i.Sacc > 15) &")
if md == 'both': s = s.replace("(len(a) * f1 * C)", "(((a.lfv > -2) | a.sid_.isin(u.sid_)).sum() * f1 * C)").replace("(len(a) * C)", "(((a.lfv > -2) | a.sid_.isin(u.sid_)).sum() * C)").replace("import os\n", "import os; d['sid_'] = d.index\n", 1)
s = s.replace("R.to_csv(O + f'halorate_{GU}.csv', index=False)", f"R.to_csv('data/planets/cj/halorate_{md}_' + GU + '.csv', index=False)"); assert 'halorate_{GU}.csv\', index' not in s; exec(s)
