"""Injections near one year: what lambda should real orbits with fitted period 330 to 400 d show?"""
import numpy as np, pandas as pd; r = pd.read_parquet('programs/planets/out/orbbias_year.parquet'); print(len(r), 'injected; null', r.null.sum(), 'null fits with S > 22:', ((r.S > 22) & r.null).sum()); r['sg'] = r.af / r.sa; r['al'] = r.lam.abs(); q = r[~r.null & (r.S > 22) & r.lam.notna()]
for lab, m in (('fitted 13 to 80 M_J', q.mf.between(13, 80)), ('fitted 5 to 80 M_J', q.mf.between(5, 80))):
    for pl, pm in (('330 to 400', q.Pf.between(330, 400)), ('345 to 385', q.Pf.between(345, 385)), ('other', ~q.Pf.between(330, 400))):
        for a, b in ((1, 5), (5, 10), (10, 1e4)):
            k = q[m & pm & q.sg.between(a, b)]
            if len(k) > 4: print('%s, P %s, sig %g to %g: n %d, lambda median %.2f, stacked %.2f, below .3: %.2f, above .7: %.2f; median true mass %.1f of fitted %.1f; ef median %.2f true %.2f' % (lab, pl, a, b, len(k), k.al.median(), np.average(k.al.clip(upper=2), weights=k.Kf ** 2), (k.al < .3).mean(), (k.al > .7).mean(), k.m.median(), k.mf.median(), k.ef.median(), k.e.median()))
n = r[r.null & r.Pf.notna()]; print('null fits: periods', np.round(np.sort(n.Pf.values)[::max(1, len(n) // 15)], 0))
