"""Share of real companions per class: mixture of the lambda values that injected REAL companions show in that class (so noise bias, year degeneracy and pieces of longer orbits are allowed for) and lambda = 0 (no companion)."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, 'programs/planets/src'); from orbrep import *; O = 'programs/planets/out/'
def inj(f): r = pd.read_parquet(O + f); r = r[(~r.null) & (r.S > 22) & r.lam.notna()].copy(); r['sg'] = r.af / r.sa; r['al'] = r.lam.abs().clip(upper=3); return r
I, Yj = inj('orbbias.parquet'), inj('orbbias_year.parquet'); F = np.linspace(0, 1, 501); SBN = [0, 5, 10, 20, 40, 1e9]
def share(lab, u, J, pr, right=False):
    u = use(u); J = J[J.Pf.between(*pr) & J.mf.between(5, 150)]; J = J[abs(np.log(J.Pf / J.P)) < .2] if right else J; ll = np.zeros(len(F)); ex = []; j = np.digitize(u.sig, SBN) - 1; jj = np.digitize(J.sg, SBN) - 1
    for k in range(5):
        v = u[j == k]; l = J.al.values[jj == k]
        if not len(v): continue
        if len(l) < 5: l = J.al.values
        x = l[None] * v.B.values[:, None]; a = np.exp(np.logaddexp(x, -x) - np.log(2) - .5 * l[None] ** 2 * v.A.values[:, None]).mean(1); ll += np.log(F[:, None] * a[None] + 1 - F[:, None]).sum(1); ex.append((np.average(np.minimum(l, 2)), v.A.sum()))
    q = np.exp(ll - ll.max()); q = np.cumsum(q) / q.sum(); e = np.array(ex); lam = stack(u)[0]; print('%-62s n %4d lambda %.2f, expected if real %.2f | share real %.2f (95%% %.2f to %.2f)' % (lab, len(u), lam[0], np.average(e[:, 0], weights=e[:, 1]), *[F[min(np.searchsorted(q, z), 500)] for z in (.5, .025, .975)]), flush=True)
if __name__ == '__main__':
    g = w[w.gold]; y = g.period.between(330, 400) & (g.sig < 10)
    for lo, hi in ((13, 40), (15, 35), (40, 80), (13, 80), (80, 150)): m = g.m2.between(lo, hi); share(f'gold {lo} to {hi} M_J, 330 to 400 d, sig < 10', g[y & m], Yj, (330, 400)); share(f'gold {lo} to {hi} M_J, all other', g[~y & m], I, (250, 3500), right=True)
    t = w[~w.old & w.m2.between(13, 80)]
    for c in ('OA strict', 'OA loose', 'Orbital'):
        k = t[t.cls == c]; share(c + ', 330 to 400 d, sig < 10', k[k.period.between(330, 400) & (k.sig < 10)], Yj, (330, 400)); share(c + ', P < 100 d, sig < 10', k[(k.period < 100) & (k.sig < 10)], I, (50, 300)); share(c + ', P 100 to 330 d, sig < 10', k[k.period.between(100, 330) & (k.sig < 10)], I, (100, 330)); share(c + ', P 400 to 1500 d, sig < 10', k[k.period.between(400, 1500) & (k.sig < 10)], I, (400, 1500)); share(c + ', P 1500 to 2000 d, sig < 40, orbit right', k[k.period.between(1500, 2000) & (k.sig < 40)], I, (1500, 2000), right=True); share(c + ', P 1500 to 2000 d, sig < 40, pieces allowed', k[k.period.between(1500, 2000) & (k.sig < 40)], I, (1500, 2000))
