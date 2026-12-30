"""Repair of completeness: repeat stored injections with the same seeds and run the visit-flip null on the data WITH the injected companion. SMP=ucd|fgk|halo nullfix.py nflips. Random star order, so any stopping point is unbiased. -> data/planets/cj/fix_<smp>.parquet (parts, resumes)"""
import os, sys; SM = os.environ['SMP']; sys.path.insert(0, 'programs/planets/src'); n = int(sys.argv[1]); sys.argv = ['x']
import ucdblind; from ucdblind import *; mod = ucdblind
if SM == 'halo': import ebblind; mod = ebblind
from cjnull import null
D = 'data/planets/cj/'; REC = []; _u = mod.ustar
def rec(*a, **k): s = _u(*a, **k); REC.append(s); return s
mod.ustar = rec
# the stored orbit and acceleration results are reused: dummies here save the refit (the signal S is recomputed and compared)
ZERO = dict(P=1., a=1., plx=1., e=0., inc=0., r=np.zeros(1), chi=1.)
class Dum:
    def pg(self, *a): return None, np.zeros((1, 1)), None
mod.acc = lambda st: Dum()
_o = Star.orbit; Star.orbit = lambda self, P0: ZERO
def go(a):
    s, r, b, nk, X = a; REC.clear(); out = mod.inj((s, r, b, nk)); o = []
    if len(out) != len(REC) or len(out) != len(X): return [dict(sid=s, bad=True)]
    for x, st, (k, S, Sacc, Pf, mf, m) in zip(out, REC, X):
        z = dict(k=k, sid=s, bad=False, passed=bool(S > 22 and Sacc > 15 and 95 < Pf < 2700 and mf > .9)); i_S = 10 if SM == 'halo' else 9; z['same'] = abs(x[i_S] - S) < 1e-3 * S
        if z['passed']: mu, be = null(st, s, n); z['lfn'] = float(np.log10(max(-np.expm1(-np.exp(-(S - mu) / be)), 1e-99))); z['mu2'], z['be2'] = mu, be
        o.append(z)
    return o
if __name__ == '__main__':
    I = pd.read_parquet(O + SM + '_inj.parquet').reset_index(drop=True); I['k'] = I.index; t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); g = cat(); G = {s: x for s, x in I.groupby('sid')}; pt = D + f'fix_{SM}.parquet'; R = pd.read_parquet(pt).to_dict('records') if os.path.exists(pt) else []; dn = {r['sid'] for r in R}
    ids = np.array(sorted(G)); np.random.default_rng(5).shuffle(ids); ids = [s for s in ids if s not in dn]; T = t[t.sid.isin(ids)]; T = dict(list(T.groupby('sid'))); J = ((s, g.loc[s], T[s], len(G[s]), list(G[s][['k', 'S', 'Sacc', 'Pf', 'mf', 'm']].itertuples(index=False, name=None))) for s in ids if s in T and s in g.index); print(SM, len(ids), 'done', len(dn), flush=True)
    for h, a in enumerate(J):
        R += go(a)
        if h % 25 == 24: pd.DataFrame(R).to_parquet(pt + '.tmp'); os.rename(pt + '.tmp', pt); print(h + 1, flush=True)
    pd.DataFrame(R).to_parquet(pt + '.tmp'); os.rename(pt + '.tmp', pt); print('DONE', SM)
