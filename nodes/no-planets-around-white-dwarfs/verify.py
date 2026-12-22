"""Re-derives every number in content.md from data/ (numpy, pandas only). About 3 minutes.
astrometry.csv: transit means of Gaia DR4 EPOCH_ASTROMETRY. t: Julian years from J2017.5 TCB (barycentric); scan_angle rad; w: along-scan position in mas with the second-order terms of straight, constant-velocity motion
removed for zero radial velocity; sigma includes 30 uas in quadrature; nuis: colour terms of the red star Stein 2051 A with Gaussian priors.
stars.csv: parallax and motion (mas, mas/yr), and the orbit period in the Gaia DR4 catalogue. sample.csv, injections.csv: blind search of 950 white dwarfs and synthetic planets in 888 of them.
python verify.py --raw also compares EGGR 199 with a fresh download of its raw epochs."""
import io, os, sys, zipfile, numpy as np, pandas as pd
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); T = pd.read_csv(H + '/astrometry.csv'); M = pd.read_csv(H + '/stars.csv').set_index('name'); K = 2.0457e-6                 # uas/yr2 = K * parallax[mas] * motion[mas/yr] * velocity[km/s] * 1e0
def setup(n, sel=None):
    d = T[T.name == n]; d = d if sel is None else d[sel(d)]; m = M.loc[n]; s, c, t, e = np.sin(d.scan_angle.values), np.cos(d.scan_angle.values), d.t.values, d.sigma.values; mu = np.hypot(m.pmra, m.pmdec); u = np.array([m.pmra, m.pmdec]) / mu
    nu = [k for k in d if k.startswith('nuis') and not k.endswith('sigma') and d[k].notna().all()]; X = np.column_stack([s, c, d.parallax_factor, t * s, t * c] + [d[k] for k in nu]); pr = np.array([d[k + '_sigma'].iloc[0] for k in nu]); return d, m, s, c, t, e, mu, u, X, pr
def fit(n, model, sel=None):
    d, m, s, c, t, e, mu, u, X, pr = setup(n, sel); h = .5 * t * t; ex = {'A': [], 'B': [h * (s * u[0] + c * u[1])], 'C': [h * s, h * c]}[model]; k = len(ex); A = np.column_stack(ex + [X]); P = np.zeros((len(pr), A.shape[1])); P[np.arange(len(pr)), A.shape[1] - len(pr) + np.arange(len(pr))] = 1 / pr
    W = np.vstack([A / e[:, None], P]); y = np.r_[d.w / e, np.zeros(len(pr))]; q, *_ = np.linalg.lstsq(W, y, rcond=None); chi = ((y - W @ q) ** 2).sum(); f = max(1, chi / (len(d) - 5 - k)); V = np.linalg.inv(W.T @ W); return q[:k] * 1e3, np.sqrt(np.diag(V)[:k] * f) * 1e3, chi, len(d), W, y, t, s, c, e
def orbit(n, model, trials=1000):
    """best Kepler orbit within 4 sigma of the catalogue period, all eccentricities and phases; probability that sign flips of whole visits do as well"""
    *_, W, y, t, s, c, e = fit(n, model); m = M.loc[n]; w = max(min(m.cat_period_error, .1 * m.cat_period), 2e-4 * m.cat_period) if m.cat_period_error < 1e3 else 2e-3 * m.cat_period; B = []
    for P in m.cat_period + w * np.linspace(-4, 4, 17):
        for ec in (0, .2, .4, .6, .75, .87):
            for ph in (np.arange(0, 1, 1 / (16 if ec > .5 else 8)) if ec else (0.,)):
                a = 2 * np.pi * (t * 365.25 / P + ph); E = a + ec * np.sin(a)
                for _ in range(30): E = E - (E - ec * np.sin(E) - a) / (1 - ec * np.cos(E))
                x, z = np.cos(E) - ec, np.sqrt(1 - ec * ec) * np.sin(E); B.append(np.column_stack([s * x, c * x, s * z, c * z]) / e[:, None])
    B = np.stack(B); Q = np.linalg.qr(W)[0]; r = y - Q @ (Q.T @ y); d = np.sort(t); v = np.searchsorted(d[np.r_[True, np.diff(d) * 365.25 > 1]], t, side='right'); Z = np.vstack([r, r * np.random.default_rng(0).choice([-1, 1], (trials, v.max() + 1))[:, v]]); Z = Z - (Z @ Q) @ Q.T; c0 = (Z ** 2).sum(1); best = np.zeros(len(Z))
    for i in range(0, len(B), 200): A = B[i:i + 200]; A = A - np.einsum('nk,fkj->fnj', Q, np.einsum('nk,fnj->fkj', Q, A)); U = np.linalg.svd(A, full_matrices=False)[0]; best = np.maximum(best, (np.einsum('fnk,mn->fmk', U, Z) ** 2).sum(-1).max(0))
    f = best / c0; return c0[0], best[0], np.mean(f[1:] >= f[0])
print('1. chi2: straight motion | plus one parameter along the motion | plus free acceleration | catalogue orbit on top of the last (p from visit sign flips)')
for n in M.index:
    if n == 'Stein 2051 A': continue
    a, b, c = (fit(n, k) for k in 'ABC'); o = orbit(n, 'B' if n == 'EGGR 199' else 'C'); print('  %-17s %7.1f | %7.1f | %7.1f  (%d transits) | orbit at %.2f d: %.1f lower, p = %.3f' % (n, a[2], b[2], c[2], a[3], M.loc[n].cat_period, o[1], o[2]))
print('2. EGGR 199: radial velocity from perspective')
for lab, sel in (('all', None), ('telescope 1', lambda d: d.fov == d.fov.min()), ('telescope 2', lambda d: d.fov != d.fov.min())):
    q, e, chi, k, *_ = fit('EGGR 199', 'B', sel); m = M.loc['EGGR 199']; g = K * m.parallax * np.hypot(m.pmra, m.pmdec); print('  %-12s %.1f +- %.1f uas/yr2 -> %.0f +- %.0f km/s' % (lab, q[0], e[0], -q[0] / g, e[0] / g))
q, e, *_ = fit('EGGR 199', 'C'); m = M.loc['EGGR 199']; mu = np.hypot(m.pmra, m.pmdec); print('  across the motion %.1f +- %.1f uas/yr2; tangential velocity %.0f km/s' % ((q[0] * m.pmdec - q[1] * m.pmra) / mu, np.hypot(e[0] * m.pmdec, e[1] * m.pmra) / mu, 4.74047 * mu / m.parallax))
print('3. van Maanen 2: free acceleration', *('%.1f +- %.1f' % x for x in zip(*fit('van Maanen 2', 'C')[:2])), 'uas/yr2 (east, north); catalogue: 615 +- 14, -1180 +- 9')
print('4. Stein 2051: accelerations after removing the perspective term for 27.86 km/s (Gaia velocity of A)'); a, b = M.loc['Stein 2051 A'], M.loc['Stein 2051 B']; d = np.array([(a.ra - b.ra) * np.cos(np.radians(b.dec)), a.dec - b.dec]) * 3600; sep = np.hypot(*d); pull = {}
for n, sg in (('Stein 2051 B', 1), ('Stein 2051 A', -1)):
    q, e, chi, k, *_ = fit(n, 'C'); m = M.loc[n]; v = q + K * m.parallax * 27.86 * np.array([m.pmra, m.pmdec]); x = sg * d / sep; pull[n] = (v @ x, np.hypot(*(e * x))); pa = lambda z: np.degrees(np.arctan2(z[0], z[1])) % 360; print('  %s: (%.1f, %.1f) +- (%.1f, %.1f), size %.1f, position angle %.1f; the other star is at %.1f' % (n, *v, *e, np.hypot(*v), pa(v), pa(x)))
(x, ex), (z, ez) = pull['Stein 2051 A'], pull['Stein 2051 B']; print('  mass ratio B/A = %.2f +- %.2f' % (x / z, x / z * np.hypot(ex / x, ez / z)))
s, I = pd.read_csv(H + '/sample.csv'), pd.read_csv(H + '/injections.csv'); I['ok'] = (I.S > 22) & (I.S_acc > 15); f = s[(s.S > 22) & (s.S_acc > 15) & (s.planet_mass < 13)]; print('5. Blind search: %d white dwarfs, %d with injections, planet-mass orbits found: %d' % (len(s), I.source_id.nunique(), len(f)))
for lab, k in (('all', I.plx > 0), ('within 20 pc', I.plx > 50)):
    n = I[k].source_id.nunique()
    for lo, hi in ((.3, 1), (1, 3), (3, 13), (1, 13)): c = I[k & I.separation_au.between(1, 5) & I.planet_mass.between(lo, hi)].ok.mean(); print('  %-13s %4.1f to %2d M_J at 1 to 5 au: completeness %.2f, %.0f effective stars, 95%% limit %.1f%%' % (lab, lo, hi, c, c * n, 299.6 / (c * n)))
if '--raw' in sys.argv:
    import requests
    r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID='1711005951573009792', RETRIEVAL_TYPE='EPOCH_ASTROMETRY', DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='csv', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=600); z = zipfile.ZipFile(io.BytesIO(r.content)); d = pd.concat([pd.read_csv(io.BytesIO(z.read(n)), low_memory=False) for n in z.namelist() if n.endswith('.csv')]); t = T[T.name == 'EGGR 199'].set_index('transit_id'); d = d[d.transit_id.isin(t.index)]
    med = lambda x: np.nanmedian([np.nan if v.strip().lower() in ('nan', 'null', '') else float(v) for v in x.strip('()[] ').split(',')][1:]); w = np.array([med(x.centroid_pos_al) - t.w[x.transit_id] for x in d.itertuples()]); print('raw epochs: %d of %d transits found; raw minus table scatter %.3f mas (second-order motion of 3.6 arcsec/yr included)' % (len(d), len(t), w.std()))
