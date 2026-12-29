"""Re-derives every number in content.md from data/ (numpy, scipy, pandas only).
python verify.py          brightness test, Gaia candidate hosts, binary model, rates, then refits of the 29 ultracool signals with independent code (about 3 minutes)
python verify.py --rates  without the refits
python verify.py --raw    also downloads the raw Gaia DR4 epochs of one signal host (DataLink) and compares them with the table
stars.csv: usable stars of three samples. S = half the log chi2 ratio (times degrees of freedom) of single star against best circular orbit; S_acc = the same after a free acceleration; companion_mass in Jupiter masses for a dark companion;
null_loc, null_scale = Gumbel fit to the largest S of 400 (ultracool) or 100 (fgk) visit sign flips. injections.csv: synthetic companions added to the epochs of signal-free sample stars and searched with the same code."""
import os, sys, numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.stats import gamma, binom, chi2
import orbitfit as of, windows, warnings; warnings.simplefilter('ignore', RuntimeWarning)
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); rd = lambda f: pd.read_csv(f'{H}/{f}.csv', low_memory=False); P, T, J, G, D = (rd(f) for f in ('ultracool_photometry', 'stars', 'injections', 'signals', 'gaia_candidates_93')); P = P.set_index('source_id'); MJ = 9.5458e-4; J2314 = 2215027510585500672      # 2MASS J23140244+6939368: too bright for its spectral type, normal for its colours, single in the raw image windows
T.loc[T.source_id == J2314, 'too_bright'] = False      # counted as one dwarf with a dark companion (window test below); the pair case is printed beside it
T.loc[T.source_id == 4188996885011268608, 'too_bright'] = True      # GJ 773 B: a pair in the raw windows (node on giants around the smallest stars)
def reference():
    d = P.copy(); d['dm'] = 5 * np.log10(d.parallax) - 10; d['ok'] = ~d.pair & ~d.young & (d.ruwe_edr3.fillna(1) < 1.4); return d
def by_colour(d, src, wise=True):
    """magnitudes above the median H of the 25 single dwarfs nearest in G-J, J-Ks (and W1-W2)"""
    f = lambda t: np.column_stack([(t.G - t.J) / .15, (t.J - t.Ks) / .12] + ([(t.W1 - t.W2) / .05] if wise else [])); X, x = f(d), f(src); k = d.ok & np.isfinite(X).all(1) & d.H.notna(); X, Y, I = X[k], (d.H + d.dm)[k].values, d.index[k]; z = (src.H + 5 * np.log10(src.parallax) - 10).values; o = np.full(len(src), np.nan)
    for i in range(len(src)):
        if np.isfinite(x[i]).all() and np.isfinite(z[i]): r = ((X - x[i]) ** 2).sum(1); r[I == src.index[i]] = 1e9; o[i] = np.median(Y[np.argsort(r)[:25]]) - z[i]
    return o
def by_type(d):
    R = []
    for b in 'J H Ks'.split():
        y = d[b] + d.dm; k = d.ok & d.spt.notna() & y.notna(); s, v = d.spt[k].values, y[k].values; o = np.full(len(d), np.nan)
        for i, (a, z) in enumerate(zip(d.spt, y)):
            if np.isfinite(a + z): r = abs(s - a); o[i] = np.median(v[r <= max(1., np.sort(r)[14])]) - z
        R.append(o)
    return np.nanmedian(R, axis=0)
def lf(S, a, b): return np.log10(np.maximum(-np.expm1(-np.exp(-(S - a) / b)), 1e-99))
J.loc[(J['sample'] != 'm_dwarf') & J.log10_fap_visit.isna(), 'log10_fap_visit'] = 0.      # chance of an injected signal, from sign flips of the epochs WITH the companion inside, exactly as for the stars
def cut(x, Sc=22, Sa=15): return (x.S > Sc) & (x.S_acc > Sa) & x.period.between(100, 1400) & ((x['sample'] == 'm_dwarf') | (x.log10_fap_visit < -3))
def rate(samples, lo, hi, m0, m1, keep_bright=False, slope=-.3, quiet=True, **k):
    # quiet: only stars where a companion could be seen count: no other signal (log10_fap_visit > -2, as for the injections) or the companion itself. quiet=False: every star, a lower limit
    s = T[T['sample'].isin(samples) & (T.host_mass > lo) & (T.host_mass <= hi) & T.colour_tested]; s = s if keep_bright else s[~s.too_bright]; i = J[J.source_id.isin(s.source_id) & J['sample'].isin(samples)]; w = i.true_mass ** slope; f = lambda x: cut(x, **k) & x.companion_mass.between(m0, m1); h = f(s); s = s[h | (s.log10_fap_visit > -2)] if quiet else s; n = int(h.sum()); good = f(i) & (i.rms_ratio.fillna(1) < 2.2)
    c = w[good].sum() / w[i.true_period.between(100, 1400) & i.true_mass.between(m0, m1)].sum(); N = len(s) * c; return dict(stars=len(s), found=n, comp=c, eff=N, f=100 * (n + .5) / N if n else np.nan, lo=100 * gamma.ppf(.16, n + .5) / N, hi=100 * gamma.ppf(.84, n + .5) / N, med=100 * gamma.ppf(.5, n + .5) / N, up=100 * chi2.ppf(.95, 2 * n + 2) / 2 / N)
BINS = [(('ultracool',), .02, .075), (('ultracool',), .075, .13), (('m_dwarf',), .13, .2), (('m_dwarf',), .2, .35), (('m_dwarf',), .35, .66), (('fgk',), .66, .85), (('fgk',), .85, 1.12)]
def trend(m0, m1, B=BINS, extra=0, **kw):
    """rate = A (M/0.5)^b: posterior of b, flat prior, A marginalised"""
    r = [rate(*b, m0, m1, **kw) for b in B]; r[0]['found'] += extra; x = np.array([np.median(T[T['sample'].isin(b[0]) & T.host_mass.between(b[1], b[2])].host_mass) for b in B]) / .5; k, n = np.array([z['found'] for z in r]), np.array([z['eff'] for z in r]); g = np.linspace(-2, 4, 1201); l = np.array([(k * np.log(n * x ** b)).sum() - k.sum() * np.log((n * x ** b).sum()) for b in g]); p = np.exp(l - l.max()); c = np.cumsum(p) / p.sum(); return np.interp([.025, .16, .5, .84, .975], c, g), r
def pairs(gam, n=400000):
    """unresolved ultracool pairs, mass ratios ~ q^gam, periods log-uniform 100 to 1400 d: dark mass an observer would infer, times the search completeness at that mass"""
    MG = np.array([12.3, 13.0, 13.8, 14.66, 15.35, 16.0, 16.6, 17.1, 18.1, 18.9, 20.0, 22., 24.]); m = np.array([.1639, .1376, .1132, .0993, .091, .0826, .0754, .0719, .0671, .0624, .0512, .044, .0367])      # field dwarfs: median M_G against mass (from M_Ks: Mann+2019, below 0.08 Dupuy & Liu 2017)
    r = np.random.default_rng(2); u = T[(T['sample'] == 'ultracool')]; M = r.choice(u.host_mass.dropna().values, n); q = r.uniform(.15 ** (gam + 1), 1, n) ** (1 / (gam + 1)); y = np.exp(r.uniform(np.log(100), np.log(1400), n)) / 365.25; mag = lambda v: np.interp(v, m[::-1], MG[::-1], left=26); l = 10 ** (-.4 * (mag(q * M) - mag(M))); a = ((1 + q) * M * y ** 2) ** (1 / 3); ph = abs(q / (1 + q) - l / (1 + l)) * a; d = np.full(n, 1e-3)
    for _ in range(40): d = ph / y ** (2 / 3) * (M + d) ** (2 / 3)
    i = J[(J['sample'] == 'ultracool') & J.true_period.between(100, 1400)]; e = np.geomspace(.2, 40, 16); k = np.digitize(i.true_mass, e) - 1; c = np.array([((i.S > 22) & (i.S_acc > 15) & (i.log10_fap_visit < -3))[k == j].mean() for j in range(15)]); d /= MJ; w = np.interp(np.log(d), np.log(np.sqrt(e[1:] * e[:-1])), c); return [float((w * ((d > lo) & (d < hi))).mean()) for lo, hi in ((.2, 1), (1, 13.3), (13.3, 40))], 2.5 * np.log10(1 + l[(d > 1) & (d < 13.3)])
if __name__ == '__main__':
    d = reference(); d['c'] = by_colour(d, P); d['s'] = by_type(d); u = d[d.core]; print('1. BRIGHTNESS TEST. single ultracool dwarfs: scatter %.2f mag around the sequence; flagged too bright: %d of %d = %.1f%%' % (1.4826 * np.nanmedian(abs(u.c[u.ok] - np.nanmedian(u.c[u.ok]))), u.too_bright.sum(), len(u), 100 * u.too_bright.mean()))
    q = d[d.pair & (d.pair_dK.abs() < .8)]; w = d[d.pair & (d.pair_dK.abs() > 2)]; print('   resolved pairs with dK < 0.8: flagged %d of %d; with dK > 2: %d of %d' % (q.too_bright.sum(), len(q), w.too_bright.sum(), len(w)))
    g = G[G['sample'] == 'ultracool'].copy(); g['c'], g['s'] = d.c.reindex(g.source_id).values, d.s.reindex(g.source_id).values; print('   ultracool signals: %d, too bright %d; 1 to 13.3 M_J: %d, too bright %d; chance at the sample rate %.0e and (six of seven, without J2314+6939) %.0e' % (len(g), g.too_bright.sum(), *(lambda z: (len(z), z.too_bright.sum()))(g[g.companion_mass.between(1, 13.3)]), binom.sf(g.too_bright.sum() - 1, len(g), u.too_bright.mean()), binom.sf(5, 7, u.too_bright.mean())))
    for r in g.sort_values('companion_mass').itertuples(): print('     %-27s %6.1f pc  P %6.0f d  %5.1f M_J  above sequence: colour %5.2f  spectral type %5.2f  %s' % (r.name if isinstance(r.name, str) else r.source_id, 1e3 / r.parallax, r.period, r.companion_mass, r.c, r.s, 'TOO BRIGHT' if r.too_bright else 'single'))
    for lab, b in (('all 25', g[g.too_bright]), ('without J2314+6939', g[g.too_bright & (g.source_id != J2314)])):
        o = [int(b.companion_mass.between(lo, hi).sum()) for lo, hi in ((.2, 1), (1, 13.3), (13.3, 40))]; print('   too bright signals at 0.2-1, 1-13.3, 13.3-40 M_J, %s: %s. Pair model scaled to the observed total, so only the split is tested:' % (lab, o))
        for gam in (0, 2, 3, 4, 6.1, 10, 15): w, x = pairs(gam); f_ = w[1] / (w[1] + w[2]); n = o[1] + o[2]; pv = min(1, 2 * min(binom.cdf(o[1], n, f_), binom.sf(o[1] - 1, n, f_))); print('     q^%-4s: split %s, two-sided p %.2f; implied pair fraction %.1f%%; planet-like pairs brighter by %.2f to %.2f mag (90%%)' % (gam, [round(sum(o) * z / sum(w), 1) for z in w], pv, 100 * sum(o) / ((T['sample'] == 'ultracool') & ((T.log10_fap_visit > -2) | T.source_id.isin(G.source_id))).sum() / sum(w), *np.percentile(x, [5, 95])))
    f = G[G['sample'] == 'fgk']; print('   control, Sun-like and K stars, same code: %d signals, too bright %d, in systems with published planets %d' % (len(f), f.too_bright.sum(), f.published.notna().sum()))
    D = D.set_index('source_id'); D['o'] = np.nanmedian([by_colour(d.assign(H=d[b]), D.assign(H=D[b]), wise=False) for b in 'G H Ks'.split()], axis=0); a = np.nanmedian([by_colour(d.assign(H=d[b]), P.assign(H=P[b]), wise=False) for b in 'G H Ks'.split()], axis=0); print('2. GAIA CANDIDATE HOSTS below 0.1 Msun: %d, with photometry %d, more than 0.45 mag too bright %d; sample %.1f%%' % (len(D), D.o.notna().sum(), (D.o > .45).sum(), 100 * np.nanmean((a > .45)[np.isfinite(a)])))
    b = D[D.gaia_host_mass < .0716]; print('   brown dwarf hosts: %d of %d too bright, %d of them between 0.45 and 1.1 mag (pair range); chance %.0e' % ((b.o > .45).sum(), len(b), b.o.between(.45, 1.1).sum(), binom.sf((b.o > .45).sum() - 1, len(b), np.nanmean((a > .45)[np.isfinite(a)]))))
    for i, r in b.sort_values('o').iterrows(): print('     %d %-27s %5.1f pc  Gaia minimum mass %4.1f M_J  above sequence %5.2f' % (i, r.sheet if isinstance(r.sheet, str) else '', r.distance_pc if 'distance_pc' in r else 1e3 / r.parallax, r.gaia_min_companion_mass / MJ, r.o))
    print('3. SECOND LIGHT IN THE RAW IMAGE WINDOWS (windows.py). Verdict only if it holds for light ~ mass^4 to mass^10'); N = {a: b if isinstance(b, str) else a for a, b in zip(g.source_id, g.name)}; w = windows.test(names=N); print('   29 signals:', w.verdict.value_counts().to_dict(), '| 1 to 13.3 M_J:', w.verdict[g[g.companion_mass.between(1, 13.3)].source_id].value_counts().to_dict())
    j = w.loc[J2314]; print('   J2314+6939: second light %.3f +- %.3f, expected for a pair %.3f, that is %.1f sigma away' % (j.second_light, j.error, j.expected_for_pair, (j.expected_for_pair - j.second_light) / j.error))
    print("   Gaia's own candidates, on Gaia's periods:"); b9 = windows.test(ids=D.index[D.gaia_host_mass < .0716], tab='windows93', names=D.sheet.dropna().to_dict()); a9 = windows.test(tab='windows93', verbose=False); print('   13 brown dwarf hosts:', b9.verdict.value_counts().to_dict(), '| all 93 hosts below 0.1 Msun:', a9.verdict.value_counts().to_dict())
    k = D.o.reindex(a9.index); print('   too bright by more than 0.45 mag:', a9.verdict[k > .45].value_counts().to_dict(), '| not too bright:', a9.verdict[k <= .45].value_counts().to_dict()); o = a9[(a9.verdict == 'PAIR')]; print('   pairs:', [int(q) for q in o.index])
    BAD = [] if w.verdict[J2314] == 'single' and (w.verdict == 'PAIR').sum() == 8 else ['windows']
    print('4. RATES, periods 100 to 1400 d. eff = stars x completeness; limit = Poisson 95%')
    for m in ((1, 13), (3, 13), (13, 40)):
        for lab, B in (('ultracool, all', (('ultracool',), .02, .2)), ('ultracool < 0.075', BINS[0]), ('ultracool 0.075-0.13', BINS[1]), ('M dwarfs 0.13-0.2', BINS[2]), ('M dwarfs 0.2-0.35', BINS[3]), ('M dwarfs 0.35-0.66', BINS[4]), ('K dwarfs 0.66-0.85', BINS[5]), ('Sun-like 0.85-1.12', BINS[6])):
            if m[0] == 13 and 'M dwarfs' in lab: continue
            r = rate(*B, *m); print('   %5.1f-%-2d M_J %-22s stars %4d found %2d completeness %.2f eff %5.0f  rate %.2f%% [%.2f, %.2f]  95%% limit %.2f%%' % (*m, lab, r['stars'], r['found'], r['comp'], r['eff'], r['med'], r['lo'], r['hi'], r['up']))
    print('   divided by every star of the sample (lower limits), 1 to 13 M_J: ' + ', '.join('%s %.2f%%' % (lab, rate(*B, 1, 13, quiet=False)['med']) for lab, B in (('all ultracool', (('ultracool',), .02, .2)), *zip(('0.13-0.2', '0.2-0.35', '0.35-0.66', '0.66-0.85', '0.85-1.12'), BINS[2:]))))
    t_ = T[T.colour_tested & ~T.too_bright]; print('   stars with another signal: ' + ', '.join('%s %.2f to %.2f Msun %.0f%%' % (b[0][0], b[1], b[2], 100 * (t_.log10_fap_visit[t_['sample'].isin(b[0]) & (t_.host_mass > b[1]) & (t_.host_mass <= b[2])] <= -2).mean()) for b in BINS))
    c_ = pd.read_csv(f'{H}/known_giants.csv').merge(T[T['sample'] == 'fgk'], on='source_id').sort_values('chance_found', ascending=False).drop_duplicates('source_id'); c_['found'] = cut(c_) & c_.companion_mass.between(1, 13); p_ = c_.chance_found; q_ = c_[c_.found | (c_.log10_fap_visit > -2)]; print('   known velocity giants around stars of 0.66 to 1.12 Msun: found %d of %d, expected from injections %.1f +- %.1f; into stars as noisy as the host %.1f' % (c_.found.sum(), len(c_), p_.sum(), np.sqrt((p_ * (1 - p_)).sum()), c_.chance_found_equal_noise.sum()))
    for z in c_.itertuples(): print('     %-14s published %6.1f d, %5.2f M_J (%s), chance %.2f; strongest signal %7.0f d, %6.2f M_J, S %5.1f, log10 chance %6.1f  %s' % (z.planet, z.period_published, z.mass_published, z.mass_type, z.chance_found, z.period, z.companion_mass, z.S, z.log10_fap_visit, 'FOUND' if z.found else 'missed'))
    U = (('ultracool',), .02, .2); x = rate(*U, 1, 13, keep_bright=True); print('   without the brightness test: %d found, %.2f%% [%.2f, %.2f] for 1 to 13 M_J' % (x['found'], x['med'], x['lo'], x['hi']))
    print('   exponent if every star counts, 1 to 13 M_J: %.2f [95%%: %.2f, %.2f]' % tuple(trend(1, 13, quiet=False)[0][[2, 0, 4]]))
    for m in ((1, 13), (3, 13)):
        a, b, c = rate(*U, *m), rate(('fgk',), .66, 1.12, *m), rate(('m_dwarf',), .13, .66, *m)
        for k, lab in ((1, 'J2314+6939 counted as a planet'), (0, 'J2314+6939 a pair')):
            t = trend(*m, extra=k - 1)[0]; pb = lambda z: binom.cdf(k, k + z['found'], a['eff'] / (a['eff'] + z['eff'])); print('   %d-%d M_J, %s: ultracool rate %.2f%% [%.2f, %.2f], 95%% limit %.2f%%; rate ~ M^%.2f [68%%: %.2f, %.2f; 95%%: %.2f, %.2f]; chance of so few at the K and Sun-like rate %.3f, at the M dwarf rate %.2f' % (*m, lab, *(100 * gamma.ppf([.5, .16, .84], k + .5) / a['eff']), 100 * chi2.ppf(.95, 2 * k + 2) / 2 / a['eff'], t[2], t[1], t[3], t[0], t[4], pb(b), pb(c)))
    s = T[(T['sample'] == 'ultracool')]; print('   expected false alarms among %d ultracool stars, any period and mass: %.2f' % (len(s), np.minimum(10 ** lf(22, s.null_loc, s.null_scale), 1e-3).sum()))
    if '--rates' in sys.argv: sys.exit()
    A = rd('signals_astrometry'); print('5. INDEPENDENT REFITS: chi2 single star -> orbit')
    for r in g.sort_values('companion_mass').itertuples():
        t = A[A.source_id == r.source_id].dropna(axis=1, how='all'); nu = [c for c in t if c.startswith('nuis') and not c.endswith('sigma')]; S, C = np.sin(t.scan_angle.values), np.cos(t.scan_angle.values); X = np.column_stack([S, C, t.parallax_factor, t.t * S, t.t * C] + [t[c] for c in nu]); m = len(nu); Q_ = np.zeros((m, X.shape[1])); Q_[np.arange(m), 5 + np.arange(m)] = [1 / t[c + '_sigma'].iloc[0] for c in nu]; B = np.vstack([X / t.sigma.values[:, None], Q_]); y = np.r_[t.w / t.sigma, np.zeros(m)]; Q = np.linalg.qr(B)[0]
        def res(q): E, N = of.offsets(q, t.t.values, r.host_mass, r.parallax)[:2]; z = np.r_[(t.w - S * E - C * N) / t.sigma, np.zeros(m)]; return z - Q @ (Q.T @ z)
        c0 = ((y - Q @ (Q.T @ y)) ** 2).sum(); rg = np.random.default_rng(0); lo = [np.log(20), -.97, -.97, -60, -.9999, -60, 0]; hi = [np.log(3e4), .97, .97, 60, .9999, 60, 12]; best = None
        for k in range(16):
            z = least_squares(res, [np.log(r.period) + .05 * rg.normal(), *(.3 * rg.normal(size=2)), rg.uniform(0, 6.28), rg.uniform(-.9, .9), rg.uniform(0, 6.28), np.log(r.companion_mass * 318)], bounds=(lo, hi), x_scale=[.05, .3, .3, 1, .5, 1, .5], max_nfev=80)
            if best is None or z.cost < best.cost: best = z
        C_ = np.linalg.pinv(best.jac.T @ best.jac) * max(1, 2 * best.cost / (len(t) - 12)); print('   %-27s %7.1f -> %6.1f (%3d)  P %6.1f +- %4.1f d  dark mass %5.2f +- %.2f M_J   table %6.1f, %5.2f' % (r.name if isinstance(r.name, str) else r.source_id, c0, 2 * best.cost, len(t), np.exp(best.x[0]), np.exp(best.x[0]) * np.sqrt(C_[0, 0]), np.exp(best.x[6]) / 317.83, np.exp(best.x[6]) / 317.83 * np.sqrt(C_[6, 6]), r.period, r.companion_mass))
    if '--raw' in sys.argv: r = g[g.name == '2MASS J08355829+0548308'].iloc[0]; t = A[A.source_id == r.source_id]; p = f'{H}/raw_check_astrometry.csv'; t.to_csv(p, index=False); of.raw('raw_check', dict(source_id=str(r.source_id))); os.remove(p); BAD += [] if windows.raw(J2314) and windows.raw(4692269642240299648) else ['raw windows']
    if BAD: sys.exit('FAILED: ' + ', '.join(BAD))
