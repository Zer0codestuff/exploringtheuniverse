"""Expected velocity amplitude of real orbits by significance and fitted period, from orbbias.py. Weight: flat in log P (100 to 50,000 d) and either flat in log mass, or with stars (above 80 M_J) ten times as common."""
import numpy as np, pandas as pd; O = 'programs/planets/out/'; r = pd.read_parquet(O + 'orbbias.parquet'); r = r[r.lam.notna()].copy(); r['sg'] = r.af / r.sa; r['al'] = r.lam.abs(); r['w'] = np.where(r.m > 80, 10., 1.)
if __name__ == '__main__':
    n = r[r.null]; print('null', len(n), 'reach S > 22 and sig > 5:', ((n.S > 22) & (n.sg > 5)).sum()); q = r[~r.null & r.mf.between(5, 80)]; print('fitted mass 5 to 80:', len(q)); W = lambda x, w: np.average(x, weights=w)
    for lab, w in (('flat mass', None), ('stars x 10', 'w')):
        print(lab, '| K-weighted lam (sum lam Kf^2 / sum Kf^2 as a stack sees it, capped), share of orbits within 20% in P, share with lam > .7, < .3')
        for a, b in ((2, 5), (5, 10), (10, 20), (20, 40), (40, 1e4)):
            for c, d in ((100, 1000), (1000, 1500), (1500, 2000), (2000, 1e6)):
                k = q[q.sg.between(a, b) & q.Pf.between(c, d) & (q.S > 22)]
                if len(k) > 7: v = k.w.values if w else np.ones(len(k)); print('  sig %4g-%-5g P %5g-%-7g n %4d  median lam %.2f mean %.2f | P right %.2f | lam>.7 %.2f <.3 %.2f | median true P of the wrong ones %.0f, true mass %.0f' % (a, b, c, d, len(k), k.al.median(), W(k.al.clip(upper=2), v), W(abs(np.log(k.Pf / k.P)) < .2, v), W(k.al > .7, v), W(k.al < .3, v), k.P[abs(np.log(k.Pf / k.P)) >= .2].median(), k.m[abs(np.log(k.Pf / k.P)) >= .2].median()))
