"""Weak one-year orbits of the gold sample, split by whether the standard pipeline has an orbit too (split chosen after the look)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from orbmix import *
a = pd.read_parquet(D + 'tab.parquet'); a = a[a.gold]; g = w[w.gold]; Y = lambda x: x.period.between(330, 400) & (x.sig < 10)
for lo, hi in ((13, 80), (15, 35), (5, 13), (80, 150)):
    for b in (True, False):
        for lab, c in (('one-year weak', Y), ('other', lambda x: ~Y(x))):
            q = lambda x: x[c(x) & x.m2.between(lo, hi) & (x.both == b)]; t = f'{lo} to {hi}, {lab}, standard orbit too: {b} (gold {len(q(a))})'; u = q(g)
            if len(use(u)) >= 5: row(t, u); share(t, u, Yj if c is Y else I, (330, 400) if c is Y else (250, 3500), right=c is not Y)
            else: print(t, 'too few')
c = pd.read_parquet('data/planets/cand/crit.parquet'); c = c[c.gold_sample == True].set_index('source_id'); k = c.join(a[['period', 'sig', 'both']]); k = k[k.period.between(330, 400) & (k.sig < 10)]; print(pd.crosstab(pd.cut(k.m2_dark, [0, 13, 15, 35, 80, 120]), k.both))
for z in ('OA strict', 'OA loose'):
    for b in (True, False): m = w[(w.cls == z) & (w.both == b) & ~w.gold & ~w.old & w.m2.between(13, 80)]; row(f'{z} not gold, sig < 10, P < 100, both {b}', m[(m.period < 100) & (m.sig < 10)]); row(f'{z} not gold, sig < 10, other P, both {b}', m[(m.period > 100) & (m.sig < 10) & ~m.period.between(330, 400)])
