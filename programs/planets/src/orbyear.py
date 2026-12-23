"""Velocity factor against fitted period in fine bins (year alias). After the look."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *
PF = [0, 50, 100, 150, 200, 250, 300, 330, 345, 360, 370, 385, 400, 430, 480, 560, 700, 1000]
def run(lab, u):
    print(lab, len(u))
    for a, b in zip(PF[:-1], PF[1:]): row(f'  P {a} to {b}', u[u.period.between(a, b)])
t = w[~w.old]
run('GOLD 5 to 80', w[w.gold & w.m2.between(5, 80)]); run('GOLD 80 to 120', w[w.gold & w.m2.between(80, 120)])
for c in ('OA strict', 'Orbital'): run(c + ' 13 to 80 sig < 10', t[(t.cls == c) & t.m2.between(13, 80) & (t.sig < 10)]); run(c + ' 13 to 80 sig > 10', t[(t.cls == c) & t.m2.between(13, 80) & (t.sig > 10)])
a = pd.read_parquet(D + 'tab.parquet'); g = a[a.gold]
print('gold by period and mass (all, with or without velocities)'); print(pd.crosstab(pd.cut(g.period, [0, 300, 330, 345, 360, 370, 385, 400, 430, 500, 600, 800, 1000, 1500, 5000]), pd.cut(g.m2, [0, 5, 13, 23, 40, 80, 150])))
y = g[g.period.between(330, 400)]; print('median sig by mass, year window against others'); print(pd.concat([y.groupby(pd.cut(y.m2, [0, 13, 23, 40, 80, 150]), observed=True).sig.median(), g[~g.index.isin(y.index)].groupby(pd.cut(g.m2, [0, 13, 23, 40, 80, 150]), observed=True).sig.median()], axis=1).to_string())
