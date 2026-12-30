"""Repairs nodes/giants-around-smallest-stars: false-alarm column in sample.csv (which stars can be searched), known velocity giants with their expected chance, verify.py rate, figure"""
import sys, os, pandas as pd, numpy as np; N = 'nodes/giants-around-smallest-stars/'; O = 'programs/planets/out/'
s = pd.read_csv(N + 'data/sample.csv'); b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid').set_index('sid')
if 'log10_fap' not in s:
    s['log10_fap'] = b.lfap.reindex(s.source_id).round(3).values; assert s.log10_fap.notna().all(); q = s.drop(columns='log10_fap'); lines = open(N + 'data/sample.csv').read().rstrip('\n').split('\n'); assert len(lines) == len(s) + 1
    open(N + 'data/sample.csv.tmp', 'w').write('\n'.join([lines[0] + ',log10_fap'] + [l + ',%g' % v for l, v in zip(lines[1:], s.log10_fap)]) + '\n'); os.rename(N + 'data/sample.csv.tmp', N + 'data/sample.csv')
k = pd.read_parquet('data/planets/cj/knownm.parquet'); k = k[['sid', 'pl_name', 'pl_orbper', 'pl_bmassj', 'pl_bmassprov', 'p']].rename(columns=dict(sid='source_id', pl_name='planet', pl_orbper='period_published', pl_bmassj='mass_published', pl_bmassprov='mass_type', p='chance_found')); k.to_csv(N + 'data/known_giants.csv', index=False, float_format='%.5g')
v = open(N + 'verify.py').read()
if 'log10_fap > -2' not in v:
    a = "k = int(f(a).sum()); c ="; assert a in v
    v = v.replace(a, "h = f(a); all_ = len(a); a = a[h | (a.log10_fap > -2)] if quiet else a; k = int(f(a).sum()); c =").replace("slope=-.3, drop=()):", "slope=-.3, drop=(), quiet=True):\n    # quiet: only stars where a planet could be seen count: no other signal (log10_fap > -2, as for the injections) or the planet itself. quiet=False: every star, a lower limit, because a planet beside another companion is missed")
    v = v.replace("('no GJ 10241', dict(drop=('GJ 10241',)))):", "('no GJ 10241', dict(drop=('GJ 10241',))), ('per sample star', dict(quiet=False))):")
    a = "if len(sys.argv) > 1 and sys.argv[1] == '--rates': sys.exit()"; assert a in v
    v = v.replace(a, """c_ = s[s.clean]; print('Stars with another signal: ' + ', '.join('%.2f to %.2f Msun %.1f%%' % (lo, hi, 100 * (c_.log10_fap[c_.star_mass.between(lo, hi)] <= -2).mean()) for lo, hi in ((.075, .2), (.2, .66))))
g_ = pd.read_csv(f'{H}/known_giants.csv').merge(c_, on='source_id'); g_['found'] = (g_.S > 22) & (g_.S_acc > 15) & g_.period.between(100, 1400) & g_.planet_mass.between(.3, 13); p_ = g_.chance_found; print('Known velocity giants in range: found %d of %d, expected from injections %.1f +- %.1f' % (g_.found.sum(), len(g_), p_.sum(), np.sqrt((p_ * (1 - p_)).sum())))
for r in g_.itertuples(): print('  %-17s published %5.1f d, chance %.2f; strongest signal %7.0f d, S %5.1f, log10 false-alarm chance %6.1f  %s' % (r.planet, r.period_published, r.chance_found, r.period, r.S, r.log10_fap, 'FOUND' if r.found else 'missed'))
""" + a); open(N + 'verify.py', 'w').write(v)
# figure
sys.argv = ['x', '--rates']; __file__ = N + 'verify.py'; sys.path.insert(0, N); src = v[:v.index('if len(sys.argv) > 1')]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(src)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; p = open('programs/planets/src/popnode.py').read(); p = p[p.index('f, ax = plt.subplots'):]; R = d; D = N[:-1]; us = s.rename(columns=dict(source_id='sid')); J_ = I.rename(columns=dict(star_mass='M', true_period='P', true_mass='m', S_acc='Sacc')); o = []
for lo, hi in ((.075, .2), (.2, .35), (.35, .66)):
    for lab, m0, m1 in (('0.3 to 3', .3, 3), ('1 to 13', 1, 13)): r = rate(lo, hi, m0, m1); o.append(dict(mass=lab, lo=lo, hi=hi, k=r[1], f=r[4][0] / 100, f16=r[4][1] / 100, f84=r[4][2] / 100)); print(lo, hi, lab, r[0], r[1], r[4].round(2))
o = pd.DataFrame(o); p = p.replace("J = I.merge(us[['sid']], on='sid');", 'J = J_;').replace('ylim=(0, 2.6)', 'ylim=(0, 2.9)'); exec(p)
