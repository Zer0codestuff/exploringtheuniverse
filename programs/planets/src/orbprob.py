"""Probability that a published orbit moves the star as predicted, learned from the velocities.
Two families: GOOD lambda ~ broad around 1 (0.7 to 2.5, shape learned), BAD lambda 0 to 0.7 (shape learned). Class probability = smooth function (boosted trees) of period, significance, eccentricity, solution type, dark mass, G; EM: E step posterior weights, M step trees with those weights, 5 folds so that every star is judged by a model that never saw it. -> data/planets/orb/prob.parquet"""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *; from sklearn.ensemble import HistGradientBoostingClassifier as H
LG = np.r_[np.arange(0, 3.01, .05)]; good = LG >= .7
def like(u): x = LG[None] * u.B.values[:, None]; z = np.logaddexp(x, -x) - np.log(2) - .5 * LG[None] ** 2 * u.A.values[:, None]; return np.exp(z - z.max(1, keepdims=True)) + 1e-9
def feat(a): return np.column_stack([np.log(a.period), np.log(a.sig.clip(.1, 1e4)), a.eccentricity, np.log(a.m2), a.cls.map({'OA strict': 0, 'OA loose': 1, 'Orbital': 2, 'Poorly': 3}).astype(float), abs(np.cos(np.radians(a.inclination))), np.log(a.parallax.clip(.05)), np.log((a.period_error.astype(float) / a.period).clip(1e-5, 10)), a.strict.astype(float), a.gof.astype(float), a.both.astype(float)])
def model(): return H(max_iter=120, learning_rate=.05, max_leaf_nodes=12, min_samples_leaf=80, l2_regularization=5., random_state=0)
def fitem(X, L, it=40, seed=0):
    n = len(X); p = np.full(n, .5); hg = good / good.sum(); hb = ~good / (~good).sum(); fold = np.random.default_rng(seed).integers(0, 5, n)
    for k in range(it):
        a, b = L @ hg, L @ hb; q = p * a / (p * a + (1 - p) * b); hg = (L * hg / a[:, None] * q[:, None]).sum(0); hb = (L * hb / b[:, None] * (1 - q)[:, None]).sum(0); s = np.array([.25, .5, .25]); sm = lambda h, m: (lambda z: z / z.sum())(np.convolve(np.pad(h, 1, 'edge'), s, 'valid') * m + 1e-6 * m); hg, hb = sm(hg, good), sm(hb, ~good); XX = np.r_[X, X]; y = np.r_[np.ones(n), np.zeros(n)]; W = np.r_[q, 1 - q]; pn = np.zeros(n)
        for f in range(5): t = np.r_[fold != f, fold != f]; pn[fold == f] = model().fit(XX[t], y[t], sample_weight=W[t]).predict_proba(X[fold == f])[:, 1]
        d = abs(pn - p).mean(); p = pn; k % 5 or print(k, 'mean p %.3f change %.4f ln L %.1f' % (p.mean(), d, np.log(p * (L @ hg) + (1 - p) * (L @ hb)).sum()), flush=True)
    return p, q, hg, hb, model().fit(XX, y, sample_weight=W)
if __name__ == '__main__':
    u = w[(w.cls != 'SB1') & (w.es > .7) & (w.f < 9) & w.m2.between(3, 150)].copy(); L = like(u); X = feat(u); print('training stars', len(u)); p, q, hg, hb, M = fitem(X, L); u['p'] = p; u['post'] = p * (L @ hg) / (p * (L @ hg) + (1 - p) * (L @ hb))
    print('GOOD shape: mean %.2f, share above 1.3: %.2f; BAD shape: mean %.2f, share below .2: %.2f' % (hg @ LG, hg[LG > 1.3].sum(), hb @ LG, hb[LG < .2].sum())); eg, eb = hg @ LG, hb @ LG
    print('CHECK out of fold: stack lambda by predicted p (expected mean = p * good + (1 - p) * bad)')
    for a, b in ((0, .1), (.1, .2), (.2, .35), (.35, .5), (.5, .65), (.65, .8), (.8, .9), (.9, .95), (.95, 1.01)): v = u[u.p.between(a, b)]; row('p %.2f to %.2f, expected %.2f' % (a, b, np.average(v.p * eg + (1 - v.p) * eb, weights=v.A.clip(upper=100))) if len(v) else '', v, nul=False) if len(v) else None
    g = u[u.gold]
    for a, b in ((0, .5), (.5, .8), (.8, .95), (.95, 1.01)): row('GOLD p %.2f to %.2f' % (a, b), g[g.p.between(a, b)], nul=False) if g.p.between(a, b).sum() else None
    al = pd.read_parquet(D + 'tab.parquet'); al = al[(al.cls != 'SB1') & (al.cls != 'other') & al.m2.between(3, 150)].copy(); al['p'] = M.predict_proba(feat(al))[:, 1]; al['post'] = u.post.reindex(al.index); al['pf'] = al.post.fillna(u.p.reindex(al.index)).fillna(al.p); al['lam'] = u.lam.reindex(al.index); al['es'] = u.es.reindex(al.index); al.to_parquet(D + 'prob.parquet'); pd.Series(dict(eg=eg, eb=eb)).to_json(D + 'prob.json')
    print('ALL ORBITS'); print(al.groupby(['cls', pd.cut(al.m2, [3, 13, 40, 80, 150])], observed=True).pf.agg(['size', 'mean', lambda s: (s > .9).sum(), lambda s: (s < .5).sum()]).round(3).to_string()); print('GOLD'); x = al[al.gold]; print(x.groupby(pd.cut(x.m2, [3, 5, 13, 23, 40, 80, 150]), observed=True).pf.agg(['size', 'sum', 'mean', lambda s: (s < .5).sum()]).round(2).to_string())
