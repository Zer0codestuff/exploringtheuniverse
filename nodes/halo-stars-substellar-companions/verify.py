"""Re-derives every number in content.md from data/ (numpy, scipy, pandas, scikit-learn).
python verify.py          samples, image test, spectrum test, rates and ratios, metallicity law, then refits of the 5 to 25 Jupiter-mass companions with separate code (about 6 minutes)
python verify.py --rates  without the refits
python verify.py --raw    also downloads the raw image windows of two stars and the epochs of one (Gaia DataLink)
stars.csv.gz: searched stars. S = half the log chi2 ratio (times degrees of freedom) of single star against best orbit, S_acc = the same after a free acceleration, companion_mass in Jupiter masses for a dark companion, above_sequence_colour = absolute G minus that of
stars of the same colour, [Fe/H] and population; origin: gse = Gaia-Enceladus box, insitu = born in the Milky Way at the same metallicity. injections.csv.gz: companions added to the epochs of signal-free sample stars. log10_fap_visit = chance of the signal from sign flips by visit, for injections made on the
epochs WITH the companion inside, exactly as for the stars (0 if another cut already fails). spectra.csv.gz: 14 principal
components of the Gaia XP spectrum, normalised so that they carry no brightness."""
import io, os, sys, warnings, zipfile, numpy as np, pandas as pd; from scipy.special import gammaln; from scipy.stats import gaussian_kde; from scipy.optimize import least_squares; import windows
warnings.simplefilter('ignore'); H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); rng = np.random.default_rng(0); NS = 200000; MJ = 9.5458e-4
S = pd.read_csv(f'{H}/stars.csv.gz').set_index('source_id'); J = pd.read_csv(f'{H}/injections.csv.gz'); G3 = ('halo', 'thick', 'thin'); BOX = ((5, 25), (25, 80)); P0, P1 = 100, 2500; BAD, EX = [], {}
S['found'] = (S.S > 22) & (S.S_acc > 15) & (S.log10_fap_visit < -3) & S.period.between(P0, P1); J['found'] = (J.S > 22) & (J.S_acc > 15) & (J.log10_fap_visit < -3); J['group'] = J.source_id.map(S.group)
pc = lambda x: '%.2f (68%% %.2f to %.2f; 95%% %.2f to %.2f)' % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5]))
def spectrum():
    """absolute G expected from the shape of the XP spectrum: Gaussian process trained on quiet stars of all groups together, brighter outliers (pairs) clipped, 10-fold. dX = measured minus expected; a pair of equal stars sits at -0.75"""
    from sklearn.gaussian_process import GaussianProcessRegressor as GP; from sklearn.gaussian_process.kernels import RBF, WhiteKernel as W, ConstantKernel as C
    X = pd.read_csv(f'{H}/spectra.csv.gz').set_index('source_id'); Z, y, q = X[[f'x{i}' for i in range(14)]].values, X.absolute_G.values, X.quiet.values.astype(bool); r = np.random.default_rng(1); fold = r.integers(0, 10, len(X)); s = r.choice(np.where(q)[0], 900, False); k = GP(C(4.) * RBF(np.full(14, 3.)) + W(.03), normalize_y=True).fit(Z[s], y[s]).kernel_; p, sd = np.zeros(len(X)), np.zeros(len(X))
    for f in range(10):
        w = np.where(q & (fold != f))[0]; w = w if len(w) < 3300 else r.choice(w, 3300, False)
        for _ in range(4): m = GP(k, optimizer=None, normalize_y=True).fit(Z[w], y[w]); e = y[w] - m.predict(Z[w]); s0 = 1.48 * np.median(abs(e - np.median(e))); w = w[(e > np.median(e) - 2.2 * s0) & (e < np.median(e) + 3 * s0)]
        p[fold == f], sd[fold == f] = m.predict(Z[fold == f], return_std=True)
    return pd.Series(np.where((sd < .5) & (abs(Z) < 6).all(1), y - p, np.nan), X.index)
def light_ratio(col, grp, ids, fT):
    """ln likelihood ratio pair / single from a brightness offset: density of the offset among quiet stars of the same group, shifted by the light of the second star"""
    z = S[col][(S.group == grp) & (S.S < 12) & S[col].between(-3, 3)]; K = gaussian_kde(z, .15); f = lambda y: K(y) * .98 + .02 / 6; i = [s for s in ids if np.isfinite(S[col][s]) and s in fT.index]; sh = 2.5 * np.log10(1 / (1 - fT[i].fillna(.5))); return pd.Series(np.where(fT[i].isna(), 0, np.log(f((S[col][i] + sh).values) / f(S[col][i].values))), i)
def mixture(l):
    """posterior of the number of dark companions among len(l), each with pair / dark likelihood ratio exp(l), free rates of both kinds"""
    e = np.array([1.]); n = len(l)
    for z in np.exp(l): e = np.convolve(e, [z, 1.]); e /= e.sum()
    k = np.arange(n + 1); p = np.log(e + 1e-300) + gammaln(k + .5) + gammaln(n - k + .5); p = np.exp(p - p.max()); return p / p.sum()
QUIET = lambda ids: int((S.log10_fap_visit.reindex(ids) > -2).sum())      # stars without another signal, the only ones in which a companion can be seen (and in which companions were injected)
def rate(ids, inj, lo, hi, l, w=None, every=False):
    """rate (%) of dark companions lo to hi among the stars ids; completeness = injections found inside the box over injections made inside it; stars counted: quiet ones and hosts of the companions (every=True: all, a lower limit)"""
    j = J[J.source_id.isin(inj)]; b = j.true_period.between(P0, P1) & j.true_mass.between(lo, min(hi, 120)); h = j.found & (j.period.between(P0, P1 * 1.08) & j.companion_mass.between(lo, hi) if hi <= 80 else b); w = np.ones(len(j)) if w is None else w.reindex(j.source_id).values; C = (h * w).sum() / (b * w).sum(); p = mixture(l); k = rng.choice(len(p), NS, p=p); return 100 * rng.gamma(k + .5) / ((len(ids) if every else QUIET(ids) + len(l)) * C), C, p @ np.arange(len(p))
if __name__ == '__main__':
    print('1. SAMPLES'); T = {c: S.index[S.group == c] for c in G3}
    for c in G3: q = S.loc[T[c]]; print('   %-5s %d stars, [Fe/H] median %.2f (16 to 84%%: %.2f to %.2f), speed against the local disc %.0f km/s, mass %.2f, distance %.0f pc; companions found below 80 Jupiter masses: %d' % (c, len(q), *q.fe_h.quantile([.5, .16, .84]), q.speed.median(), q.star_mass.median(), 1e3 / q.parallax.median(), (q.found & q.companion_mass.between(5, 80)).sum()))
    print('2. SECOND LIGHT IN THE RAW IMAGE WINDOWS'); W = windows.test(verbose=False, laws=(4.,)); tr = pd.read_csv(f'{H}/windows_tracks.csv').set_index('source_id'); fT = pd.Series([windows.light(a / b, 4.) for a, b in zip(tr.a, tr.sep)], tr.index)
    S['dX'] = spectrum(); s_ = S[(S.S < 12) & S.dX.notna()]; print('3. SPECTRUM TEST. scatter of quiet stars (mag): ', {c: round(float(1.48 * (s_.dX[s_.group == c] - s_.dX[s_.group == c].median()).abs().median()), 2) for c in G3})
    R, tab = {}, []
    for c in G3:
        for lo, hi in BOX:
            i = S.index[(S.group == c) & S.found & S.companion_mass.between(lo, hi)]; lw = W.ln_ratio.reindex(i).fillna(0); lx = light_ratio('dX', c, i, fT).reindex(i); lc = light_ratio('above_sequence_colour', c, i, fT).reindex(i).fillna(0); v = W.verdict.reindex(i)
            for lab, l in (('images', lw), ('images+spectrum', lw + lx.fillna(lc)), ('images+colour', lw + lc), ('all', lw * 0 - 40.)): R[lab, c, lo] = rate(T[c], T[c], lo, hi, l.values)
            tab.append((c, f'{lo}-{hi}', len(i), (v == 'PAIR').sum(), (v == 'single').sum(), len(i) - v.isin(['PAIR', 'single']).sum(), round(R['images+spectrum', c, lo][2], 1), round(R['images+spectrum', c, lo][1], 2), pc(R['images+spectrum', c, lo][0])))
            if lo == 5: S.loc[i, 'lnp'] = lw + lx.fillna(lc)
    print('4. RATES, periods 100 to 2500 d\n' + pd.DataFrame(tab, columns='group mass_box found image_pair image_single image_open expected_dark completeness dark_rate_percent'.split()).to_string(index=False))
    print('   stars without another signal: ' + ', '.join('%s %d of %d (%.1f%%)' % (c, QUIET(T[c]), len(T[c]), 100 * QUIET(T[c]) / len(T[c])) for c in G3))
    for lo, hi in BOX: print('   %d to %d, divided by every star of the sample (lower limits): ' % (lo, hi) + ', '.join('%s %.2f%%' % (c, np.median(R['images+spectrum', c, lo][0]) * (QUIET(T[c]) + sum(t[2] for t in tab if t[0] == c and t[1] == f'{lo}-{hi}')) / len(T[c])) for c in G3))
    n_, k_ = sum(t[2] for t in tab), sum(t[6] for t in tab); hn, hk = sum(t[2] for t in tab if t[0] == 'halo'), sum(t[6] for t in tab if t[0] == 'halo'); print('   twins among the halo companions of 5 to 80 Jupiter masses: %.0f of %d; all groups %.0f of %d' % (hn - hk, hn, n_ - k_, n_))
    for lab in ('images+spectrum', 'images', 'images+colour', 'all'):
        for c in ('halo', 'thick'): L, U = R[lab, c, 5][0] / R[lab, 'thin', 5][0], R[lab, c, 25][0] / R[lab, 'thin', 25][0]; print('   %-16s %-5s / thin: 5 to 25: %s | 25 to 80: %s | Q %s, P(Q<1) %.3f' % (lab, c, pc(L), pc(U), pc(L / U), (L < U).mean()))
    print('   images+spectrum halo / thick: 5 to 25: %s | 25 to 80: %s' % tuple(pc(R['images+spectrum', 'halo', m][0] / R['images+spectrum', 'thick', m][0]) for m in (5, 25)))
    L, U = (R['images+spectrum', 'halo', m][0] / R['images+spectrum', 'thin', m][0] for m in (5, 25)); print('5. METALLICITY LAW rate ~ 10^(b [Fe/H]), every group with the [Fe/H] of its own stars'); fe = {c: S.fe_h[T[c]].dropna().clip(-2.5, .5).values for c in G3}; b = np.linspace(-2, 4, 241); law = lambda c: np.array([np.mean(10 ** (z * fe[c])) / np.mean(10 ** (z * fe['thin'])) for z in b]); q_ = law('halo'); b = b[:q_.argmin() + 1]; print('   the law stops falling at b = %.2f, halo / thin %.2f, where the metal-rich tail of the halo sample takes over; b = 1.2 expects %.2f' % (b[-1], q_.min(), np.interp(1.2, b, q_[:len(b)])))
    moe = lambda z: np.interp(z, [-3, -1, -.2, .5], [.53, .40, .24, .10]); cb = moe(fe['halo']).mean() / moe(fe['thin']).mean()
    for m, lab in ((5, '5 to 25'), (25, '25 to 80')):
        for t in ('images+spectrum', 'images', 'images+colour', 'all'): X = R[t, 'halo', m][0] / R[t, 'thin', m][0]; s = np.interp(-X, -law('halo'), b); EX[t, m] = s; print('   %-8s Jupiter masses, %-16s b = %.2f (68%% %.2f to %.2f; 95%% %.2f to %.2f); share of the posterior at b > 1.2: %.4f, at the end of the range: %.4f; halo / thin above the %.2f of close binaries: %.4f' % (lab, t, *np.percentile(s, [50, 16, 84, 2.5, 97.5]), (s > 1.2).mean(), (s >= b[-1] - .02).mean(), cb, (X > cb).mean()))
    print('6. BORN IN ANOTHER GALAXY? Gaia-Enceladus box against stars born here at the same metallicity (images + colour)'); w = S.origin_weight; O = dict(gse=S.index[S.origin == 'gse'], accreted=S.index[S.origin.isin(['gse', 'retrograde'])], insitu=S.index[S.origin == 'insitu']); Y = {}
    for k, ix in O.items():
        for lo, hi in ((1, 13), (13, 80), (80, 400)):
            i = S.index[S.index.isin(ix) & S.found & S.companion_mass.between(lo, hi)]; lc = pd.concat([light_ratio('above_sequence_colour', c, [s for s in i if S.group[s] == c], fT) for c in S.group[i].unique()]) if len(i) else pd.Series(dtype=float); lc = lc.reindex(i).fillna(0); Y[k, lo] = rate(ix, ix, lo, hi, (W.ln_ratio.reindex(i).fillna(0) + lc).values, w if k == 'insitu' else None); print('   %-8s %6s: %d stars, found %d, dark %.1f, completeness %.2f, rate %s' % (k, f'{lo}-{hi}', len(ix), len(i), Y[k, lo][2], Y[k, lo][1], pc(Y[k, lo][0])))
    for lo in (13, 80): print('   from %d: gse / in situ %s | all accreted / in situ %s' % (lo, pc(Y['gse', lo][0] / Y['insitu', lo][0]), pc(Y['accreted', lo][0] / Y['insitu', lo][0])))
    Q = L / U; BAD += [] if .2 < np.median(Q) < .8 and .8 < (Q < 1).mean() < .95 and abs(np.median(EX['images+spectrum', 25])) < .15 else ['ratio']
    if '--rates' not in sys.argv:
        A = pd.read_csv(f'{H}/signals_astrometry.csv.gz'); print('7. INDEPENDENT REFITS of the companions of 5 to 25 Jupiter masses: chi2 single star -> orbit'); far = 0
        from orbits import refit
        for s in S.index[S.found & S.companion_mass.between(5, 25) & S.group.isin(G3)]:
            r = S.loc[s]; o = refit(A[A.source_id == s], r.star_mass, r.parallax, r.period, r.companion_mass); bad = abs(o['m'] - r.companion_mass) > 2.5 * np.hypot(o['em'], .05 * r.companion_mass); far += bad; print('   %-6s %d  %7.1f -> %6.1f (%3d)  P %6.0f +- %4.0f  mass %5.1f +- %4.1f, table %5.1f  ln(pair/dark) %5.1f%s' % (r.group, s, o['c0'], o['c1'], o['n'], o['P'], o['eP'], o['m'], o['em'], r.companion_mass, r.lnp, '  differs' if bad else ''))
        print('   refits that differ from the table by more than 2.5 sigma: %d' % far); BAD += ['refits'] if far > 4 else []
    if '--raw' in sys.argv: BAD += [] if all([windows.raw(1732989587058316800), windows.raw(int(tr.index[(tr.sep - 30).abs().argmin()]))]) else ['raw windows']
    if BAD: sys.exit('FAILED: ' + ', '.join(BAD))
