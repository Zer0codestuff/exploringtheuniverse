"""Re-derives the headline numbers from the tables in data/ with its own code (numpy, scipy, pandas only; no project imports). About 1 minute per star.
python verify.py            fits and tests
python verify.py --raw      also downloads the raw Gaia DR4 epochs (DataLink) and checks the astrometry table against them
<star>_astrometry.csv: transit means of Gaia DR4 EPOCH_ASTROMETRY. t in Julian years from J2017.5 TCB (barycentric), scan_angle in rad, w along-scan position in mas with the
second-order motion terms (and, for red stars, the held-out telescope-offset calibration) already removed, sigma includes 30 uas in quadrature. nuis1..: nuisance terms, Gaussian priors in meta.
<star>_rv.csv: nightly velocities in m/s. meta 'hg': Hipparcos-Gaia mean proper motion (Brandt 2021) in the DR4 frame: pmRA, pmDE, errors, mean epochs."""
import glob, io, json, os, sys, zipfile, numpy as np, pandas as pd
from scipy.optimize import least_squares
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'); ME, MJ = 3.00349e-6, 317.83; AUYR = 4740.47                              # Earth in solar masses, Jupiter in Earths, 1 au/yr in m/s
def kepler(M, e):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi; E = M + e * np.sin(M)
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def offsets(q, t, Ms, plx):
    """star's reflex motion (east, north) in mas and velocity in m/s. q = ln P[d], sqrt(e) sin w, sqrt(e) cos w, mean anomaly at t=0, cos i, node, ln m[Earth]"""
    P = np.exp(q[0]) / 365.25; e = min(q[1] ** 2 + q[2] ** 2, .97); w = np.arctan2(q[1], q[2]); ci = np.clip(q[4], -1, 1); m = np.exp(q[6]) * ME; a = m / (Ms + m) * ((Ms + m) * P * P) ** (1 / 3); E = kepler(2 * np.pi * t / P + q[3], e); r = 1 - e * np.cos(E)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); L, O = nu + w, q[5]; N = r * (np.cos(L) * np.cos(O) - np.sin(L) * np.sin(O) * ci); Ea = r * (np.cos(L) * np.sin(O) + np.sin(L) * np.cos(O) * ci)
    return a * plx * Ea, a * plx * N, 2 * np.pi * a / P * np.sqrt((1 - ci * ci) / (1 - e * e)) * AUYR * (np.cos(L) + e * np.cos(w)), a * plx, 2 * np.pi * a / P * np.sqrt((1 - ci * ci) / (1 - e * e)) * AUYR
class Fit:
    def __init__(s, tag, hg=True, rv=True, keep=None):
        s.o = json.load(open(f'{H}/{tag}_meta.json')); d = pd.read_csv(f'{H}/{tag}_astrometry.csv'); d = d if keep is None else d[keep(d)]; f = f'{H}/{tag}_rv.csv'; s.v = pd.read_csv(f) if rv and os.path.exists(f) else None; s.t, s.th = d.t.values, d.scan_angle.values; s.M, s.plx = s.o['M'], s.o['parallax']
        S, C = np.sin(s.th), np.cos(s.th); X = np.column_stack([S, C, d.parallax_factor, s.t * S, s.t * C] + [d[c] for c in d if c.startswith('nuis')]); ns = s.o['nuis_sigma']; k = X.shape[1]; P = np.zeros((len(ns), k)); P[np.arange(len(ns)), np.arange(5, k)] = 1; s.n = len(d); rows, y, e = [X, P], [d.w.values, np.zeros(len(ns))], [d.sigma.values, np.array(ns)]
        s.h = s.o['hg'] if hg else None
        if s.h: G = np.zeros((2, k)); G[0, 3] = G[1, 4] = 1; rows.append(G); y.append(np.array(s.h[:2])); e.append(np.array(s.h[2:4]))
        s.X, s.y, s.e, s.np = np.vstack(rows), np.concatenate(y), np.concatenate(e), len(ns); s.jit = {} if s.v is None else {i: 3. for i in s.v.ins.unique()}
    def ast(s, q):
        E, N = offsets(q, s.t, s.M, s.plx)[:2]; z = [np.sin(s.th) * E + np.cos(s.th) * N, np.zeros(s.np)]
        if s.h: g = np.linspace(-1.2, 1.2, 9); a, b = offsets(q, s.h[5] + g, s.M, s.plx), offsets(q, s.h[4] + g, s.M, s.plx); z.append(np.array([a[k].mean() - b[k].mean() for k in (0, 1)]) / (s.h[5] - s.h[4]))
        return np.concatenate(z)
    def lin(s, X, r, e): A = X / e[:, None]; z = r / e; return z - A @ np.linalg.lstsq(A, z, rcond=None)[0]
    def ev(s): return np.hypot(s.v.e.values, s.v.ins.map(s.jit).values.astype(float))
    def I(s): return pd.get_dummies(s.v.ins).values.astype(float)
    def ra(s, q=None, extra=None): return s.lin(s.X if extra is None else np.column_stack([s.X, extra]), s.y - (0 if q is None else s.ast(q)), s.e)
    def rr(s, q=None): return s.lin(s.I(), s.v.rv.values - (0 if q is None else offsets(q, s.v.t.values, s.M, s.plx)[2]), s.ev())
    def res(s, q): return s.ra(q) if s.v is None else np.r_[s.ra(q), s.rr(q)]
    def solve(s, P0, n=14, seed=0):
        rng = np.random.default_rng(seed); lo = [np.log(5), -.97, -.97, -60, -.9999, -60, 0]; hi = [np.log(3e4), .97, .97, 60, .9999, 60, 12]; b = None
        for it in range(3 if s.v is not None else 1):
            for k in range(n if it == 0 else 1):
                x0 = np.r_[np.log(P0) + .04 * rng.normal(), .25 * rng.normal(size=2), rng.uniform(0, 6.28), rng.uniform(-.9, .9), rng.uniform(0, 6.28), rng.uniform(3.5, 7)] if it == 0 else b.x; r = least_squares(s.res, np.clip(x0, np.array(lo) + 1e-3, np.array(hi) - 1e-3), bounds=(lo, hi), x_scale=[.05, .3, .3, 1, .5, 1, .5], max_nfev=150)
                if b is None or r.cost < b.cost or (it and k == 0): b = r
            if s.v is not None:
                x = s.rr(b.x) * s.ev()
                for i in s.jit: k = (s.v.ins == i).values; s.jit[i] = np.sqrt(max((x[k] ** 2).mean() * len(x) / max(len(x) - 6, 1) - (s.v.e.values[k] ** 2).mean(), .25))
        return least_squares(s.res, b.x, x_scale=[.05, .3, .3, 1, .5, 1, .5], max_nfev=200)
def circ(t, y, e, I, P):
    out = []
    for p in P: a = 2 * np.pi * t * 365.25 / p; A = np.column_stack([I, np.cos(a), np.sin(a)]) / e[:, None]; out.append(((y / e - A @ np.linalg.lstsq(A, y / e, rcond=None)[0]) ** 2).sum())
    return np.array(out)
def raw(tag, o):
    import requests
    r = requests.post('https://gea.esac.esa.int/data-server/data', data=dict(ID=o['source_id'], RETRIEVAL_TYPE='EPOCH_ASTROMETRY', DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='csv', RELEASE='Gaia DR4', USE_ZIP_ALWAYS='true'), timeout=600); z = zipfile.ZipFile(io.BytesIO(r.content)); d = pd.concat([pd.read_csv(io.BytesIO(z.read(n)), low_memory=False) for n in z.namelist() if n.endswith('.csv')]); arr = lambda s: np.array([np.nan if x.strip().lower() in ('nan', 'null', '') else float(x) for x in s.strip('()[] ').split(',')]); t = pd.read_csv(f'{H}/{tag}_astrometry.csv').set_index('transit_id'); d = d[d.transit_id.isin(t.index)]; dw = []
    for x in d.itertuples(): w = arr(x.centroid_pos_al)[1:]; dw.append(np.nanmedian(w) - t.w[x.transit_id])
    print('  raw epochs: %d of %d table transits found, table minus raw: scatter %.3f mas (motion terms, calibration, median against mean)' % (len(d), len(t), np.std(dw)))
def main(tag):
    F = Fit(tag); o = F.o; print('==', o['name'], 'Gaia DR4', o['source_id']); 
    if '--raw' in sys.argv: raw(tag, o)
    p = o['posterior']; r = F.solve(p['P'][2]); q = r.x; C = np.linalg.pinv(r.jac.T @ r.jac); a = offsets(q, np.zeros(1), F.M, F.plx); c0, c1 = (F.ra() ** 2).sum(), (F.ra(q) ** 2).sum()
    print('  joint best fit: P %.1f +- %.1f d, e %.2f, i %.0f deg, m %.1f +- %.1f Earth = %.2f Jupiter, semi-axis %.0f uas, K %.1f m/s' % (np.exp(q[0]), np.exp(q[0]) * np.sqrt(C[0, 0]), q[1] ** 2 + q[2] ** 2, np.degrees(np.arccos(q[4])), np.exp(q[6]), np.exp(q[6]) * np.sqrt(C[6, 6]), np.exp(q[6]) / MJ, 1e3 * a[3], a[4])); print('  published posterior: P %.0f [%.0f, %.0f], m %.0f [%.0f, %.0f] Earth (68%%)' % (p['P'][2], p['P'][1], p['P'][3], p['m_ME'][2], p['m_ME'][1], p['m_ME'][3]))
    print('  astrometric chi2, %d transits: single star %.1f, joint orbit %.1f' % (F.n, c0, c1)); T = np.column_stack([.5 * F.t ** 2 * np.sin(F.th), .5 * F.t ** 2 * np.cos(F.th)]); m = len(F.y) - F.n; Z = np.zeros((m, 2))
    if F.h: Z[-2, 0] = Z[-1, 1] = (F.h[4] + F.h[5]) / 2
    print('  constant acceleration since 1991 (distant companion): %.1f' % (F.ra(extra=np.vstack([T, Z])) ** 2).sum())
    if F.v is not None:
        v = F.v; print('  velocity rms %.1f -> %.1f m/s over %d nights' % (v.rv.std(), (F.rr(q) * F.ev()).std(), len(v))); g = np.exp(np.linspace(np.log(100), np.log(6000), 6000)); c = circ(v.t.values, v.rv.values, F.ev(), F.I(), g); print('  velocities alone, circular orbit: best P %.0f d (chi2 %.1f, constant %.1f)' % (g[c.argmin()], c.min(), (F.rr() ** 2).sum()))
        A = Fit(tag, rv=False); b = min((A.solve(P0, 12) for P0 in (np.exp(q[0]), 1.3 * np.exp(q[0]))), key=lambda x: x.cost); print('  astrometry alone: best orbit chi2 %.1f (P %.0f d) against %.1f at the joint orbit' % (2 * b.cost, np.exp(b.x[0]), (A.ra(q) ** 2).sum()))
    for i in (0, 1): f = Fit(tag, keep=lambda d: d.fov == i); print('  telescope %d alone: single star %.1f -> joint orbit %.1f (%d transits)' % (i + 1, (f.ra() ** 2).sum(), (f.ra(q) ** 2).sum(), f.n))
    y0 = F.X[:F.n]; e = F.e[:F.n]; d0 = np.sort(F.t); g = np.searchsorted(d0[np.r_[True, np.diff(d0) * 365.25 > 1]], F.t, side='right'); r = F.y - F.X @ np.linalg.lstsq(F.X / F.e[:, None], F.y / F.e, rcond=None)[0]; Q0 = np.linalg.qr(F.X / F.e[:, None])[0]; pr = np.exp(np.linspace(np.log(20), np.log(6000), 900)); B = []
    for x in pr: c, z = np.cos(2 * np.pi * F.t * 365.25 / x), np.sin(2 * np.pi * F.t * 365.25 / x); s_, c_ = np.sin(F.th), np.cos(F.th); b_ = np.vstack([np.column_stack([s_ * c, s_ * z, c_ * c, c_ * z]), np.zeros((len(F.y) - F.n, 4))]) / F.e[:, None]; b_ = b_ - Q0 @ (Q0.T @ b_); B.append(np.linalg.qr(b_)[0])
    B = np.stack(B); rng = np.random.default_rng(0); sg = np.vstack([np.ones(F.n), rng.choice([-1, 1], (1000, g.max() + 1))[:, g]]); R_ = np.column_stack([sg * r[:F.n], np.tile(r[F.n:], (1001, 1))]) / F.e; R_ = R_ - (R_ @ Q0) @ Q0.T; fr = (np.einsum('pnk,mn->pmk', B, R_, optimize=True) ** 2).sum(2).max(0) / (R_ ** 2).sum(1)
    print('  visit-level null (sign flips of %d visits, 1000 trials, 20 to 6000 d, circular): chi2 drop fraction %.3f, null 99%% %.3f, null maximum %.3f' % (g.max(), fr[0], np.quantile(fr[1:], .99), fr[1:].max()))
    s = f'{H}/{tag}_sindex.csv'
    if os.path.exists(s):
        d = pd.read_csv(s); P = np.exp(q[0]) / 365.25; A = np.column_stack([np.ones(len(d)), np.cos(2 * np.pi * d.t / P), np.sin(2 * np.pi * d.t / P)]); k = np.linalg.lstsq(A, d.S, rcond=None)[0]; print('  Ca II S index: correlation with velocity %.2f (Spearman), amplitude at the orbital period %.4f' % (d.S.corr(d.rv, method='spearman'), np.hypot(*k[1:])))
    f = f'{H}/controls.csv'
    if os.path.exists(f) and tag == 'hd9986': d = pd.read_csv(f); A = Fit(tag, hg=False); g = (A.ra() ** 2).sum() - (A.ra(extra=np.vstack([T, np.zeros((len(A.y) - A.n, 2))])) ** 2).sum(); print('  acceleration gain %.1f; %d of %d control stars reach it' % (g, (d.gain >= g).sum(), len(d)))
    f = f'{H}/null_orbit.csv'
    if os.path.exists(f) and tag == 'hd9986':
        d = pd.read_csv(f); B = Fit(tag, rv=False); R = Fit(tag); u = least_squares(lambda x: R.rr(np.r_[x[:4], 0., 0., x[4]]), np.r_[q[:4], q[6]], x_scale=[.05, .3, .3, 1, .5]).x      # orbit from velocities only, edge-on reference
        def oriented(z): ci = z[0]; return np.r_[u[:4], ci, z[1], u[4] - .5 * np.log(1 - ci * ci)]                       # mass follows from K
        g = (B.ra() ** 2).sum() - min(2 * least_squares(lambda z: B.ra(oriented(z)), [c, O], bounds=([-.98, -60], [.98, 60])).cost for c in (-.5, .5) for O in (0, 1.6, 3.1, 4.7)); print('  velocity-only orbit, two free angles: chi2 gain %.1f; control stars: median %.1f, largest %.1f, %d of %d reach it' % (g, d.gain.median(), d.gain.max(), (d.gain >= g).sum(), len(d)))
for f in sorted(glob.glob(f'{H}/*_meta.json')): main(os.path.basename(f)[:-10])
