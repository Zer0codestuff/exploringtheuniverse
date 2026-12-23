"""Calibration of the published probabilities with the images: pair share against what each probability implies, and the corrected odds. -> out/candcal.txt"""
import sys; sys.path.insert(0, 'programs/planets/src'); import pandas as pd, numpy as np; from candeval import share; O = 'programs/planets/out/'; w = pd.read_parquet(O + 'candfinal.parquet'); w = w[w.test == 'width'].copy(); g = pd.read_parquet('data/planets/cand/crit.parquet').drop_duplicates('source_id').set_index('source_id'); w['pdark'] = g.p_dark.reindex(w.index); w['low'] = w.lowmass_candidate_hrd_proba; w['mh'] = g.metallicity_conditionned.reindex(w.index); lo = lambda p: np.log(p / (1 - p)); r = lambda l: np.exp(np.clip(l, -20, 20))
def fit(k, c):  # odds of dark = A * odds^B
    P = w.loc[k, c].clip(1e-3, 1 - 1e-3).values; R = r(w.l[k].values); a, b = np.meshgrid(np.linspace(-2, 8, 201), np.linspace(-.5, 3, 141), indexing='ij'); L = np.zeros(a.shape)
    for q, z in zip(lo(P), R): F = 1 / (1 + np.exp(a + b * q)); L += np.log(1 - F + F * z)
    p = np.exp(L - L.max()); p /= p.sum(); i = np.unravel_index(p.argmax(), p.shape); m = lambda x, q: np.interp(q, np.cumsum(q_ := p.sum(1 if x == 'a' else 0)), (a[:, 0] if x == 'a' else b[0])); base = 0.
    for q, z in zip(lo(P), R): F = 1 / (1 + np.exp(q)); base += np.log(1 - F + F * z)
    return 'ln odds = %.2f (%.2f to %.2f) + %.2f (%.2f to %.2f) x published ln odds; ln L gain over the published %.1f' % (a[i], *m('a', [.16, .84]), b[i], *m('b', [.16, .84]), L.max() - base)
L = w.pexo > .5; print('likely planets (exoplanet probability above 0.5): pairs %s; implied by 1 - lowmass probability %.3f; by 1 - exoplanet probability (includes masses above 20 M_J) %.3f; p_dark known for %d, implied %.3f, measured there %s' % (np.round(share(w.l[L].values), 4), 1 - w.low[L].mean(), 1 - w.pexo[L].mean(), (L & w.pdark.notna()).sum(), 1 - w.pdark[L].mean(), np.round(share(w.l[L & w.pdark.notna()].values), 4)))
for c in ('low', 'pexo', 'pdark'):
    print(c)
    for a, b in ((0, .05), (.05, .2), (.2, .35), (.35, .5), (.5, .6), (.6, .7), (.7, .8), (.8, .9), (.9, .99), (.99, 1.01)):
        k = (w[c] >= a) & (w[c] < b); print('  %.2f to %.2f %5d stars implied %.3f measured %.3f (%.3f to %.3f; 95%% %.3f to %.3f)' % (a, b, k.sum(), 1 - w[c][k].mean(), *share(w.l[k].values)))
    print('  fit all:', fit(w[c].notna(), c)); print('  fit 0.05 to 0.99:', fit(w[c].between(.05, .99), c))
print('where is the published number off (0.35 < lowmass probability < 0.9)'); K = w.low.between(.35, .9); w['ratio'] = np.log10(w.a / w.sep)
for c, e in (('phot_g_mean_mag', (0, 11, 13, 15, 20)), ('bp_rp', (0, .8, 1.2, 1.8, 2.4, 5)), ('mp', (0, 8, 11, 14, 20, 100)), ('ratio', (-4, -2.3, -2.1, -1.9, -1.7, 0)), ('period', (0, 700, 1200, 1800, 9999))):
    for a, b in zip(e, e[1:]): k = K & w[c].between(a, b); print('  %s %.4g to %.4g: %4d stars implied %.2f measured %.3f (95%% %.3f to %.3f)' % (c, a, b, k.sum(), 1 - w.low[k].mean(), *share(w.l[k].values)[[0, 3, 4]]))
