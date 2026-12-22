"""Model-free check of the triple-star node: does eclipse depth of the inner pair rank the outer inclination, within narrow period-ratio bins, and do controls that borrow the same depths show nothing?
Second question: can orbit quality (significance, inclination error) explain it?"""
import numpy as np, pandas as pd; from scipy.stats import spearmanr, rankdata
D = 'nodes/triple-star-alignment/data/'; a = pd.read_csv(D + 'eclipsing.csv'); c = pd.read_csv(D + 'controls.csv').merge(a[['source_id', 'eclipse_depth_mag']], left_on='matched_eclipsing_binary', right_on='source_id'); rng = np.random.default_rng(0)
a['u'], c['u'] = a.cos_i_outer.abs(), c.cos_i_outer.abs(); E = [10, 100, 200, 400, 800, 1600, 3200, 1e4]
print('ratio bin        n   edge-on(|cos i|<0.2) EB  control   rho(depth,|cos i|) EB      p      control    p    partial rho EB (outer period, significance, error, inner period, mass removed)')
def part(d, cols):
    X = np.column_stack([np.ones(len(d))] + [rankdata(d[k]) for k in cols]); f = lambda v: v - X @ np.linalg.lstsq(X, v, rcond=None)[0]; return np.corrcoef(f(rankdata(d.eclipse_depth_mag)), f(rankdata(d.u)))[0, 1]
for l, h in zip(E[:-1], E[1:]):
    p, q = a[(a.period_ratio >= l) & (a.period_ratio < h)], c[(c.period_ratio >= l) & (c.period_ratio < h)]; r, s = spearmanr(p.eclipse_depth_mag, p.u), spearmanr(q.eclipse_depth_mag, q.u)
    print('%5d-%5d %6d        %.3f             %.3f          %+.3f         %.1e     %+.3f  %.2f     %+.3f' % (l, h, len(p), (p.u < .2).mean(), (q.u < .2).mean(), r[0], r[1], s[0], s[1], part(p, ['outer_period_d', 'orbit_statistic', 'cos_i_outer_err', 'inner_period_d', 'inner_mass_msun'])))
# deep against shallow, all ratios above 200: distribution width
k = a[a.period_ratio > 200]; g = pd.qcut(k.eclipse_depth_mag, 5); print(k.groupby(g, observed=True).u.agg(['size', lambda x: (x < .1).mean(), lambda x: (x < .2).mean(), lambda x: ((x > .2) & (x < .5)).mean(), lambda x: (x > .7).mean()]).round(3).to_string())
