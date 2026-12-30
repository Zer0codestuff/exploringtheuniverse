"""Does our own rate rise with star mass and metals as in the velocity survey? rate = A 10^(b [Fe/H]) M^g; Poisson likelihood star by star, completeness of each star from injections into the 80 most similar stars (mass, distance, brightness). Post hoc. All stars and stars outside the survey."""
import sys, io, contextlib; sys.path.insert(0, 'programs/planets/src')
with contextlib.redirect_stdout(io.StringIO()): from cjfinal import *
import cjcomp; B = cjcomp.B; s = pd.read_parquet(D + 'final_sample.parquet').drop_duplicates('sid').set_index('sid').drop([1271209611223823232, 528767648745379200, 1387349065960639232]); b_ = BOX; w = B.m ** -.3; i = ins(B.P, B.m, b_); dd = det(B) & ins(B.Pf, B.mf, b_); g = pd.DataFrame(dict(sid=B.sid, a=w * i, f=w * dd)).groupby('sid').sum(); q = s.loc[[x for x in g.index if x in s.index]]; g = g.loc[q.index]
Z = lambda t: np.column_stack([t.M / .1, np.log(t.plx) / .3, t.G / 1.]); A, C = Z(q), Z(s); c = np.empty(len(s))
for k in range(len(s)): j = np.argpartition(((A - C[k]) ** 2).sum(1), 80)[:80]; c[k] = g.f.values[j].sum() / g.a.values[j].sum()
s['c'] = c; s['fe'] = s.fe.fillna(s.fe.mean()).clip(-1, .5); print('mean completeness', c.mean().round(3), 'hosts', s.host.sum()); G1, G2 = np.meshgrid(np.linspace(-1, 5, 61), np.linspace(-6, 12, 91), indexing='ij')
for lab, t in (('ALL', s), ('OUTSIDE', s[~s.shared.astype(bool)])):
    h = t.host.values.astype(bool); L = np.zeros(G1.shape); LM = np.log(t.M.values); F_ = t.fe.values
    for k in np.ndindex(G1.shape): r = np.log(10) * G1[k] * F_ + G2[k] * LM; L[k] = r[h].sum() - h.sum() * np.log((t.c.values * np.exp(r)).sum())
    P = np.exp(L - L.max()); P /= P.sum(); 
    for nm, x, m in (('metals b', G1[:, 0], P.sum(1)), ('mass g', G2[0], P.sum(0))): print(lab, nm, '%.2f [%.2f, %.2f], 95%% %.2f to %.2f' % tuple(np.interp([.5, .16, .84, .025, .975], np.cumsum(m), x)), '| share below 0: %.3f' % m[x <= 0].sum() + ('' if nm != 'mass g' else ' | above 4.4: %.3f' % m[x >= 4.4].sum()))
    for lo, hi in ((.6, .75), (.75, .9), (.9, 1.2)): u = t[t.M.between(lo, hi)]; k = int(u.host.sum()); e = u.c.sum(); print('   M %.2f to %.2f: %d stars, %d hosts, completeness %.2f, rate %.2f%% [%.2f, %.2f]' % (lo, hi, len(u), k, u.c.mean(), *(100 * gamma.ppf([.5, .16, .84], k + .5) / e)))
    for lo, hi in ((-1, -.15), (-.15, .05), (.05, .6)): u = t[t.fe.between(lo, hi)]; k = int(u.host.sum()); e = u.c.sum(); print('   [Fe/H] %.2f to %.2f: %d stars, %d hosts, rate %.2f%% [%.2f, %.2f]' % (lo, hi, len(u), k, *(100 * gamma.ppf([.5, .16, .84], k + .5) / e)))
