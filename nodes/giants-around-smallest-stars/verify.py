"""Re-derives every rate in content.md from data/ (numpy, scipy, pandas only), then refits each detected orbit from the transit tables with independent code.
python verify.py         rates, thresholds, ratio test, orbit refits (about 3 minutes)
python verify.py --raw   also downloads the raw Gaia DR4 epochs (DataLink) of GJ 13265 B and compares them with the table
sample.csv: usable M dwarfs. clean = False for the 5% with the largest CCD scatter and for pairs seen in the raw image windows. S = half the log chi2 ratio (times degrees of freedom) of single star against best circular orbit; S_acc = the same after a free acceleration; planet_mass in Jupiter masses from the Kepler fit.
ccd_scatter_ratio: scatter of the CCDs within a transit over that of the 80 nearest stars in G and colour. injections.csv: synthetic planets added to the epochs of 2450 signal-free sample stars, searched with the same code."""
import json, os, sys, numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.stats import gamma, binom
import orbitfit as of, windows
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); s, I, d = (pd.read_csv(f'{H}/{f}.csv') for f in ('sample', 'injections', 'detections')); I['clean'] = I.source_id.map(s.set_index('source_id').clean)
def rate(lo, hi, m0, m1, clean=True, Sc=22, Sa=15, slope=-.3, drop=(), quiet=True):
    # quiet: only stars where a planet could be seen count: no other signal (log10_fap > -2, as for the injections) or the planet itself. quiet=False: every star, a lower limit, because a planet beside another companion is missed
    a = s[s.star_mass.between(lo, hi) & (s.clean | (not clean)) & ~s.name.str.strip().isin(drop)]; i = I[I.star_mass.between(lo, hi) & (I.clean | (not clean))]; w = i.true_mass ** slope; f = lambda x: (x.S > Sc) & (x.S_acc > Sa) & x.period.between(100, 1400) & x.planet_mass.between(m0, m1)
    h = f(a); all_ = len(a); a = a[h | (a.log10_fap > -2)] if quiet else a; k = int(f(a).sum()); c = (w * f(i)).sum() / (w * (i.true_period.between(100, 1400) & i.true_mass.between(m0, m1))).sum(); n = len(a) * c; return len(a), k, c, n, 100 * gamma.ppf([.5, .16, .84, .025, .975], k + .5) / n
print('Stars with a planet, periods 100 to 1400 d. Completeness = found inside the box / injected inside the box.')
for lab, kw in (('main result', {}), ('no image cut', dict(clean=False)), ('stricter S > 30', dict(Sc=30)), ('flat mass prior', dict(slope=0.)), ('no GJ 10241', dict(drop=('GJ 10241',))), ('per sample star', dict(quiet=False))):
    for m0, m1 in ((.3, 3), (1, 13), (.3, 13)):
        R = [rate(lo, hi, m0, m1, **kw) for lo, hi in ((.075, .2), (.2, .66), (.075, .66))]; print('%-16s %4.1f-%-2d M_J ' % (lab, m0, m1) + ' | '.join('%s: %d of %d, C %.2f, %.2f%% [%.2f, %.2f]' % (n, r[1], r[0], r[2], *r[4][:3]) for n, r in zip(('<0.2', '0.2-0.66', 'all'), R)))
        g = np.random.default_rng(0); x = g.gamma(R[0][1] + .5, 1 / R[0][3], 400000) / g.gamma(R[1][1] + .5, 1 / R[1][3], 400000); print('%27s small/large star ratio %.2f, 95%% %.2f to %.2f, one-sided p(equal rates) %.3f' % ('', np.median(x), *np.percentile(x, [2.5, 97.5]), binom.sf(R[0][1] - 1, R[0][1] + R[1][1], R[0][3] / (R[0][3] + R[1][3]))))
c_ = s[s.clean]; print('Stars with another signal: ' + ', '.join('%.2f to %.2f Msun %.1f%%' % (lo, hi, 100 * (c_.log10_fap[c_.star_mass.between(lo, hi)] <= -2).mean()) for lo, hi in ((.075, .2), (.2, .66))))
g_ = pd.read_csv(f'{H}/known_giants.csv').merge(c_, on='source_id'); g_['found'] = (g_.S > 22) & (g_.S_acc > 15) & g_.period.between(100, 1400) & g_.planet_mass.between(.3, 13); p_ = g_.chance_found; print('Known velocity giants in range: found %d of %d, expected from injections %.1f +- %.1f' % (g_.found.sum(), len(g_), p_.sum(), np.sqrt((p_ * (1 - p_)).sum())))
for r in g_.itertuples(): print('  %-17s published %5.1f d, chance %.2f; strongest signal %7.0f d, S %5.1f, log10 false-alarm chance %6.1f  %s' % (r.planet, r.period_published, r.chance_found, r.period, r.S, r.log10_fap, 'FOUND' if r.found else 'missed'))
if len(sys.argv) > 1 and sys.argv[1] == '--rates': sys.exit()
BAD = []; T = pd.read_csv(f'{H}/detections_astrometry.csv'); print('\nSecond light in the raw image windows (see windows.py)'); N = d.set_index('source_id').name.to_dict(); w = windows.test(names=N); k = d[(d.star_mass < .2) & d.clean & d.mass_fit.between(.3, 3)].source_id; a = w.verdict.reindex(k)
print('  planets of 0.3 to 3 M_J around stars below 0.2 Msun: %d of %d hosts proven single' % ((a == 'single').sum(), len(k))); b = d[d.clean & d.source_id.isin(w.index[w.verdict == 'PAIR'])]; print('  pairs left among the counted planets:', len(b)); BAD += ['window test'] if (a != 'single').any() or len(b) or w.verdict[4188996885011268608] != 'PAIR' else []
print('\nIndependent orbit refits: chi2 single star -> orbit (transits). "off" = how far, in sigma, the table mass and the published median mass lie from the refit (profile likelihood, all other elements free)')
for r in d.itertuples():
    t = T[T.source_id == r.source_id].dropna(axis=1, how='all'); nu = [c for c in t if c.startswith('nuis') and not c.endswith('sigma')]; S, C = np.sin(t.scan_angle.values), np.cos(t.scan_angle.values); X = np.column_stack([S, C, t.parallax_factor, t.t * S, t.t * C] + [t[c] for c in nu]); m = len(nu)
    P = np.zeros((m, X.shape[1])); P[np.arange(m), 5 + np.arange(m)] = [1 / t[c + '_sigma'].iloc[0] for c in nu]; A = np.vstack([X / t.sigma.values[:, None], P]); y = np.r_[t.w / t.sigma, np.zeros(m)]; Q = np.linalg.qr(A)[0]; plx = 1e3 / r.distance_pc
    def res(q): E, N = of.offsets(q, t.t.values, r.star_mass, plx)[:2]; z = np.r_[(t.w - S * E - C * N) / t.sigma, np.zeros(m)]; return z - Q @ (Q.T @ z)
    c0 = ((y - Q @ (Q.T @ y)) ** 2).sum(); g = np.random.default_rng(0); lo = [np.log(20), -.97, -.97, -60, -.9999, -60, 0]; hi = [np.log(3e4), .97, .97, 60, .9999, 60, 12]; b = None
    for k in range(16):
        f = least_squares(res, [np.log(r.period_fit) + .05 * g.normal(), *(.3 * g.normal(size=2)), g.uniform(0, 6.28), g.uniform(-.9, .9), g.uniform(0, 6.28), np.log(r.mass_fit * 318)], bounds=(lo, hi), x_scale=[.05, .3, .3, 1, .5, 1, .5], max_nfev=80)
        if b is None or f.cost < b.cost: b = f
    off = []; sc = max(1., 2 * b.cost / (len(t) - 12))
    for mm in (r.mass_fit, r.planet_mass):          # chi2 rise when the mass is held at the table value
        if mm != mm: continue
        z = min((least_squares(lambda v: res([*v, np.log(mm * 317.83)]), [*(b.x[:6] if k == 0 else [b.x[0] + .02 * g.normal(), *(.4 * g.normal(size=2)), g.uniform(0, 6.28), g.uniform(-.9, .9), g.uniform(0, 6.28)])], bounds=(lo[:6], hi[:6]), x_scale=[.05, .3, .3, 1, .5, 1], max_nfev=80) for k in range(9)), key=lambda f: f.cost); off.append(np.sqrt(max(2 * (z.cost - b.cost), 0) / sc))
    BAD += [r.name] if max(off) > 2 or abs(np.exp(b.x[0]) / r.period_fit - 1) > .15 else []
    print('  %-11s %8.1f -> %6.1f (%3d)  P %6.1f d  m %5.2f M_J (e %.2f)   table: P %6.1f, m %5.2f   off %s' % (r.name, c0, 2 * b.cost, len(t), np.exp(b.x[0]), np.exp(b.x[6]) / 317.83, b.x[1] ** 2 + b.x[2] ** 2, r.period_fit, r.mass_fit, ' '.join('%.1f' % x for x in off)))
if '--raw' in sys.argv: r = d[d.name == 'GJ 13265 B'].iloc[0]; t = T[T.source_id == r.source_id]; p = f'{H}/raw_check_astrometry.csv'; t.to_csv(p, index=False); of.raw('raw_check', dict(source_id=str(r.source_id))); os.remove(p); BAD += [] if all([windows.raw(3200303384927512960), windows.raw(4188996885011268608)]) else ['raw windows']
print('ALL PASSED' if not BAD else 'FAILED, refit more than 2 sigma from the table: ' + ', '.join(BAD)); sys.exit(bool(BAD))
