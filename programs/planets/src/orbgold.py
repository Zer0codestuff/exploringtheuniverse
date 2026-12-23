"""Gold sample star by star, and repaired controls (after the look, see LOG.md)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *
g = w[w.gold & w.m2.between(5, 80)]; print(g[g.es > 2].groupby(pd.cut(g.m2, [5, 13, 23, 40, 60, 80]), observed=True).one.value_counts().unstack().fillna(0).astype(int))
c = ['cls', 'period', 'eccentricity', 'inclination', 'sig', 'm1', 'm2', 'K', 'nv', 'es', 'lam', 'f', 'one', 'p_dark', 'vbroad', 'grvs_mag', 'drift']; x = g[(g.es > 2) & (g.m2 < 40) & (g.f < 9)].sort_values('m2'); print(x[c].round(2).to_string())
print('gold, big scale:', (g.f >= 9).sum(), g[g.f >= 9][c].round(2).head(20).to_string())
for lab, u in (('e < 0.5', g[g.eccentricity < .5]), ('e 0.5 to 0.8', g[g.eccentricity.between(.5, .8)]), ('e > 0.8', g[g.eccentricity > .8]), ('sin i < 0.3', g[np.sin(np.radians(g.inclination)) < .3]), ('sin i > 0.3', g[np.sin(np.radians(g.inclination)) > .3])): row('gold 13 to 40 M_J ' + lab, u[u.m2.between(13, 40)])
