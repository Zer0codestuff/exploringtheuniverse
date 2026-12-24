"""FORECAST of the red hosts test (no blue colour of any new star is read): how many heavy companions (>= 0.95) beside hosts below 0.55 would show extra blue light if all were single white dwarfs born at a constant rate? Host g from G and BP-RP is a mean relation of single red dwarfs, not the star's own g."""
import numpy as np, pandas as pd, joblib; from scipy.stats import poisson, norm
G0, P = joblib.load('data/planets/hwd/grid.joblib'); g = pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz', low_memory=False); g = g[(g.m2 >= .95) & (g.m1 < .55)].copy(); old = set(pd.read_csv('programs/planets/out/rdblue_heavy.csv').source_id); g['old'] = g.source_id.isin(old); T = np.linspace(np.log10(4600), np.log10(58000), 500)
r = pd.read_parquet('data/planets/hv/rdsel.parquet'); r = r.reset_index() if 'source_id' not in r else r; r = r[(r.M2 >= .95) & (r.M1 < .55) & (r.period > 100) & ~r.wdhost.astype(bool) & ~r.source_id.isin(g.source_id)]; print('GAMS', len(g), 'of these opened before', g.old.sum(), '; more in my own red dwarf sample', len(r), 'opened', r.source_id.isin(old).sum())
def one(m, plx, G, MKs, T0, dg, lim, band, A0=0.1, n=1):
    q = np.clip(m / n, .45, 1.36); k = P if q > 1.05 else G0; X = np.column_stack([np.full(500, q), T]); a = 10 ** k['age'](X) / 1e9; w = k[band](X) + 5 * np.log10(100 / plx) - 2.5 * np.log10(n); h = np.isfinite(a) & np.isfinite(w) & (w < min(G + dg, lim)); return min(a[h].max() / T0, 1) if h.any() else 0.
S = g[~g.old]; print('new stars', len(S), 'median mass %.2f, distance %.0f pc, G %.1f' % (S.m2.median(), 1000 / S.parallax_corrected.median(), S.phot_g_mean_mag.median()), '; dec > -30:', (S.dec > -30).sum()); GR = 1.55      # g - G of a red dwarf of BP-RP 2.4
for nm, s in (('new', S), ('all', g)):
    for T0 in (8, 10):
        for lab, dg, lim, band, sel in (('g or BP, 3 errors (WD 18% of host g)', GR + 1.85, 99, 'g', s.dec > -90), ('u at SDSS depth, where dec > -5 and |b| > 25 (WD 60% of host u)', GR + 2.6 + .55, 22.2, 'u', (s.dec > -5) & (s.b.abs() > 25))):
            for n in (1, 2): z = s[sel]; e = np.array([one(a.m2, a.parallax_corrected, a.phot_g_mean_mag, 0, T0, dg, lim, band, n=n) for a in z.itertuples()]); f = .02 * len(z); E = e.sum(); k = np.arange(0, 60); c = np.argmax(poisson.sf(k - 1, f) < .00135); print('%-4s birth %d Gyr, %-66s %d white dwarf(s) each: %d stars, expected %.1f + %.1f false; separation %.1f sigma; chance to reach 3 sigma above none %.2f; chance of zero if all %.3f' % (nm, T0, lab, n, len(z), E, f, E / np.sqrt(E * (1 - E / max(len(z), 1)) + f), poisson.sf(c - 1, E + f), np.prod(1 - e) * np.exp(-f)))
# best case: the full likelihood of the blue excess (share of host g; error 6%, 2% outliers with a flat tail as metal poor hosts and blends give) by simulation of both cases
Z = pd.concat([g[['m2', 'parallax_corrected', 'phot_g_mean_mag', 'old']].set_axis(['m', 'p', 'G', 'old'], axis=1), r[['M2', 'parallax', 'phot_g_mean_mag']].set_axis(['m', 'p', 'G'], axis=1).assign(old=True)]); rng = np.random.default_rng(2); pdf0 = lambda x: .98 * norm.pdf(x, 0, .06) + .02 * np.where((x > -.2) & (x < 3), 1 / 3.2, 1e-3)
def shares(a, n, T0): q = np.clip(a.m / n, .45, 1.36); k = P if q > 1.05 else G0; X = np.column_stack([np.full(500, q), T]); age = 10 ** k['age'](X) / 1e9; w = k['g'](X) + 5 * np.log10(100 / a.p) - 2.5 * np.log10(n); ok = np.isfinite(age) & np.isfinite(w); o = np.argsort(age[ok]); return np.interp((np.arange(200) + .5) / 200 * T0, age[ok][o], 10 ** (-.4 * (w[ok][o] - a.G - GR)), right=0.)
def noise(n): return np.where(rng.random(n) < .02, rng.uniform(-.2, 3, n), rng.normal(0, .06, n))
for nm, z in (('38 new stars', Z[~Z.old.astype(bool)]), ('all %d stars' % len(Z), Z)):
    for T0 in (8, 10):
        for n in (1, 2):
            N = 3000; L0, L1 = np.zeros(N), np.zeros(N)
            for a in z.itertuples():
                s_ = shares(a, n, T0); f1 = lambda x: np.array([pdf0(x - y) for y in s_]).mean(0)
                x = noise(N); L0 += np.log(f1(x) / pdf0(x)); x = noise(N) + rng.choice(s_, N); L1 += np.log(f1(x) / pdf0(x))
            t = np.quantile(L0, .99865); u = np.quantile(L1, .00135); print('likelihood, %-13s birth %d Gyr, %d white dwarf(s) each: ln L ratio if none %.1f (%.1f to %.1f), if all %.1f (%.1f to %.1f); chance to exclude "none" at 3 sigma if all %.2f; to exclude "all" at 3 sigma if none %.2f' % (nm, T0, n, *np.percentile(L0, [50, 16, 84]), *np.percentile(L1, [50, 16, 84]), (L1 > t).mean(), (L0 < u).mean()))
