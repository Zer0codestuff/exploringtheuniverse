"""Final rates without the three blended visual pairs; wrong periods among detected injections; slopes again (cjslope with hosts removed)"""
import sys, io, contextlib; sys.path.insert(0, 'programs/planets/src')
with contextlib.redirect_stdout(io.StringIO()): from cjfinal import *
import cjcomp; BAD = [1271209611223823232, 528767648745379200, 1387349065960639232]; s = pd.read_parquet(D + 'final_sample.parquet').drop_duplicates('sid'); s = s[~s.sid.isin(BAD)]; d2 = d[~d.sid.isin(BAD)]; B = cjcomp.B
for lab, q in (('ALL', s), ('OUTSIDE', s[~s.shared.astype(bool)]), ('SHARED', s[s.shared.astype(bool)])):
    for nm in ('short', 'long', 'box'):
        b = BX[nm]; k = int((d2.sid.isin(q.sid) & d2.P.between(*b[:2])).sum()); o = []
        for sl in (-.3, 0., -.6): c = comp(b, sl); o.append(c[0] + c[1])
        l = leaks(b, len(q)); z = (gamma.ppf([.025, .16, .5, .84, .975], k + .5) - l) / (len(q) * o[0]) * 100; print(f'{lab:8s}{nm:6s} N {len(q)} hosts {k} factor {o[0]:.3f} leaks {l:.1f}: {z[2]:.2f}% [{z[1]:.2f}, {z[3]:.2f}], 95% {z[0]:.2f} to {z[4]:.2f}; flat weights {z[2]*o[0]/o[1]:.2f}, m^-0.6 {z[2]*o[0]/o[2]:.2f}')
x = det(B) & ins(B.Pf, B.mf, BOX); w = B.m ** -.3
for nm, k in (('365 to 1500', x & (B.Pf < 1500)), ('1500 to 3000', x & (B.Pf >= 1500))): r = abs(np.log(B.Pf[k] / B.P[k])); print('fitted period', nm, ': off by more than 20%%: %.1f%%, more than 50%%: %.1f%%' % (100 * w[k][r > np.log(1.2)].sum() / w[k].sum(), 100 * w[k][r > np.log(1.5)].sum() / w[k].sum()))
s30 = d2[(d2.S > 30)]; c = comp(BOX, SC=30); print('S > 30: hosts', len(s30), 'rate %.2f' % (100 * (len(s30) - 4) / len(s) / (c[0] + c[1])))
a30 = d2.plx > 1000 / 30; 
import cjcomp as cc
for nm, near in (('< 30 pc', True), ('30 to 40 pc', False)):
    ss = s[(s.plx > 1000 / 30) == near]; m = B.sid.isin(ss.sid); w = B.m ** -.3; i = ins(B.P, B.m, BOX) & m; f = (w[x & m].sum()) / w[i].sum(); k = int(d2.sid.isin(ss.sid).sum()); z = (gamma.ppf([.16, .5, .84], k + .5) - 4.1 * len(ss) / len(s)) / len(ss) / f * 100; print(nm, len(ss), 'hosts', k, 'factor %.2f rate %.2f [%.2f, %.2f]' % (f, z[1], z[0], z[2]))
