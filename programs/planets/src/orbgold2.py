"""Gold sample by significance, one-year window and mass (after the look)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *
a = pd.read_parquet(D + 'tab.parquet'); a = a[a.gold]; g = w[w.gold]; Y = lambda x: x.period.between(330, 400)
for lo, hi in ((5, 13), (13, 40), (40, 80), (80, 120), (13, 80)):
    for lab, c in (('year, sig < 10', lambda x: Y(x) & (x.sig < 10)), ('year, sig > 10', lambda x: Y(x) & (x.sig > 10)), ('other P, sig < 5', lambda x: ~Y(x) & (x.sig < 5)), ('other P, sig 5 to 10', lambda x: ~Y(x) & x.sig.between(5, 10)), ('other P, sig > 10', lambda x: ~Y(x) & (x.sig > 10)), ('all', lambda x: x.sig > 0)):
        q = a[c(a) & a.m2.between(lo, hi)]; row('%d to %d, %s (gold has %d)' % (lo, hi, lab, len(q)), g[c(g) & g.m2.between(lo, hi)])
