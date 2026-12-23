"""Likelihood of a pair of ordinary stars against one star with a dark companion, from the second light measured in the images.
A pair of coeval stars (light ~ mass^n, 0.2 mag scatter) moves its light centre by d = |mass share - light share| x separation. Many mass ratios give the observed wobble a; all of them are summed. A pair with light share f stretches the images by f(1-f) D^2."""
import numpy as np
LAWS = (3., 4.5, 6.); Q = np.linspace(.05, 1, 191); EPS = np.linspace(-2, 2, 21) * .2; WE = np.exp(-.5 * (EPS / .2) ** 2); WE /= WE.sum()
def family(n):
    """light share, wobble / separation, separation relative to two equal stars, weight. Only mass ratios above that of the largest wobble: below it the companion is faint and heavy, and the mass from the wobble already tells"""
    r = Q[:, None] ** n * 10 ** (.4 * EPS[None]); f = r / (1 + r); d = Q[:, None] / (1 + Q[:, None]) - f; y = Q / (1 + Q) - Q ** n / (1 + Q ** n); k = Q >= Q[y.argmax()]; s = ((1 + Q[:, None]) * (1 + r) ** (-1 / n) / (2 * 2 ** (-1 / n))) ** (1 / 3); return f[k].ravel(), abs(d[k]).ravel(), np.broadcast_to(s, f.shape)[k].ravel(), np.broadcast_to(WE, f.shape)[k].ravel()
FAM = {n: family(n) for n in LAWS}
def lnratio(x, s, w):
    """x, s: second light f(1-f) and its error; w: table with a, a_error, pair_separation [mas], equal_pair_response. Returns the lowest and highest ln(pair / dark companion) over the three laws of light, and those of the middle law"""
    A = []
    for n in LAWS:
        f, d, sc, p = FAM[n]; floor = 1e-4 * p.sum() / 21; o = []
        for xi, si, a, sa, sep, eq in zip(x, s, w.a.values, w.a_error.fillna(0).values, w.pair_separation.values, w.equal_pair_response.clip(lower=.02).values):
            sg = np.hypot(np.hypot(sa, .05 * a) / sep, .004); g = p * np.exp(-.5 * ((d * sc - a / sep) / sg) ** 2); t = g.sum()
            if not t > floor: o.append(-20.); continue      # no pair moves its light centre that far
            xt = eq / .25 * f * (1 - f) * sc ** 2; st = np.hypot(si, .1 * xt); o.append(np.log((g / t * si / st * np.exp(np.clip(-.5 * ((xi - xt) / st) ** 2 + .5 * (xi / si) ** 2, -700, 700))).sum() + 1e-300))
        A.append(np.clip(o, -20, 20))
    A = np.array(A); return A.min(0), A.max(0), A[1]
def share(l, g=np.linspace(0, 1, 1001)):
    """share of pairs in a group: median, 68% and 95% range, flat prior"""
    r = np.exp(np.clip(np.asarray(l, float), -20, 20)); p = np.zeros(len(g))
    for i in range(0, len(r), 500): p += np.log(np.maximum(1 - g[:, None] * (1 - r[None, i:i + 500]), 1e-12)).sum(1)
    p = np.exp(p - p.max()); c = np.cumsum(p) / p.sum(); return np.interp([.5, .16, .84, .025, .975], c, g)
