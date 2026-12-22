"""Absolute eclipse times of TIC 140659978 with the symmetry-axis zero point: rerun ecl.mid at the old epochs, compare with the old tables and with the coordinator's times."""
import sys; sys.path.insert(0, 'programs/planets/src'); import ecl, numpy as np, pandas as pd, pickle
S = 4653000064764423040; d = pd.read_parquet(f'data/planets/eb/lc/{S}.parquet'); P = 9.440098; co = pickle.load(open('data/planets/coord_tic.pkl', 'rb')); W = float(sys.argv[1])
for j, nm in enumerate(('pri', 'sec')):
    o = pd.read_csv(f'programs/planets/out/ecl_{S}_{nm}.csv'); t0 = (o.t - o.n * P).median(); r, sp = ecl.mid(d, P, t0, W); x = r.assign(T=r.t + r.oc / 86400).merge(o.assign(To=o.t + o.oc / 86400)[['sec', 'n', 'To', 'e']], on=['sec', 'n'], suffixes=('', '_o')); D = (x['T'] - x.To) * 86400; q = co[j]; i = np.array([abs(x['T'] - v).values.argmin() for v in q.t]); C = (q.t.values - x['T'].values[i]) * 86400; C = C[abs(C) < 900]
    print(nm, 'n', len(r), 'old', len(o), 'new minus old: median %.0f s scatter %.0f' % (D.median(), 1.48 * abs(D - D.median()).median()), '| coordinator minus new: median %.0f s scatter %.0f (n %d)' % (np.median(C), 1.48 * np.median(abs(C - np.median(C))), len(C)))
    if len(sys.argv) > 2: r.to_csv(f'programs/planets/out/ecl_{S}_{nm}_abs.csv', index=False)
