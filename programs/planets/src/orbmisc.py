"""After the look: (1) does twin blending explain small lambda? (2) pile-up of fitted periods at one year; (3) sample definitions of the gold sample."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *
t = w[~w.old]; o = t[(t.cls == 'Orbital') & t.m2.between(13, 80)]; h = o.lowmass_candidate_hrd_proba
for lab, m in (('no value', h.isna()), ('< 0.1', h < .1), ('0.1 to 0.5', h.between(.1, .5)), ('0.5 to 0.9', h.between(.5, .9)), ('> 0.9', h > .9)):
    for a, b, s in ((500, 1000, 20), (500, 1000, 5), (1500, 2000, 5)): row(f'Orbital P {a}-{b} sig > {s}: Gaia probability dark {lab}', o[m & o.period.between(a, b) & (o.sig > s) & (o.sig < (20 if s == 5 else 1e9))], nul=False)
a = pd.read_parquet(D + 'tab.parquet'); B = [250, 275, 300, 315, 330, 345, 360, 370, 385, 400, 415, 430, 460, 500, 550]
for c in ('OA strict', 'OA loose', 'Orbital', 'Poorly'):
    q = a[(a.cls == c) & a.m2.between(5, 80)]; x = pd.DataFrame({k: np.histogram(v.period, B)[0] / np.diff(B) for k, v in (('sig<5', q[q.sig < 5]), ('5-10', q[q.sig.between(5, 10)]), ('10-20', q[q.sig.between(10, 20)]), ('>20', q[q.sig > 20]))}, index=B[:-1]); print(c, 'orbits per day of period'); print(x.round(2).T.to_string())
g = a[a.gold]; x = pd.DataFrame({k: np.histogram(v.period, B)[0] / np.diff(B) for k, v in (('sig<5', g[g.sig < 5]), ('5-10', g[g.sig.between(5, 10)]), ('>10', g[g.sig > 10]))}, index=B[:-1]); print('gold'); print(x.round(2).T.to_string()); print('gold sig<5 or 3: ', (g.sig < 5).sum(), (g.sig < 3).sum(), len(g), g.cls.value_counts().to_dict()); print(g[['significance', 'sig', 'period', 'eccentricity', 'parallax', 'm1', 'p_dark']].describe(percentiles=[.02, .5, .98]).round(2).to_string())
