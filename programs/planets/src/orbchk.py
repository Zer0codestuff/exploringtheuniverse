import sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *
for c in ('rv_used', 'rv_used_in_astrometry', 'original_solution_types'): print(pd.crosstab(w[c].astype(str), w.cls).head(12).to_string())
t = w[~w.old & w.m2.between(13, 80) & ~w.gold & w.period.between(330, 400) & (w.sig < 10)]
for c in ('OA strict', 'OA loose', 'Orbital'): row(c + ' not gold, 330-400 sig<10', t[t.cls == c]); row(c + ' not gold, 345-385 sig<10', t[(t.cls == c) & t.period.between(345, 385)])
g = w[w.gold & w.m2.between(13, 80)]; y = g.period.between(330, 400) & (g.sig < 10)
for f in ('Orbital', 'OA strict', 'Poorly'): row('gold year weak ' + f, g[y & (g.cls == f)])
u = use(g[y]); v = [stack(u.drop(i))[0][0] for i in u.index]; print('leave one out', min(v), max(v)); print(u.one.value_counts().to_dict())
u = w[(w.cls == 'Orbital') & w.period.between(1500, 2000) & (w.sig < 40) & w.m2.between(13, 80)]; print('rv_used split'); [row(str(k), x) for k, x in u.groupby(u.rv_used.astype(str))]
from orbmix import share, Yj
u = g[y]; k = min(use(u).index, key=lambda i: stack(use(u).drop(i))[0][0]); print(k, u.loc[k, ['cls', 'period', 'eccentricity', 'sig', 'm1', 'm2', 'es', 'lam', 'f']].to_dict()); share('gold year weak without this star', u.drop(k), Yj, (330, 400))
for b in (True, False): row(f'gold year weak, two solutions {b}', g[y & (g.both == b)]); row(f'strict, not gold, year weak, two solutions {b}', t[(t.cls == 'OA strict') & (t.both == b)]); row(f'loose year weak, two solutions {b}', t[(t.cls == 'OA loose') & (t.both == b)])
