"""B2: own Kepler fit of the raw epochs, visit bootstrap, halves, and companion mass if dark. usage: bdfit.py <id> [...]"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd, build; from scipy.optimize import least_squares, brentq; from bdcap import mann
H = pd.read_csv('programs/planets/out/win_bd.csv').set_index('source_id'); K_ = pd.read_parquet('data/planets/bd/cap.parquet')
def model(b, P, e, ph, ex=None):
    t = b.t.values; M = np.mod(2 * np.pi * (t * 365.25 / P - ph), 2 * np.pi); E = M + e * np.sin(M)
    for _ in range(50): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); s, c = np.sin(b.th.values), np.cos(b.th.values); X = [s, c, t * s, t * c, b.fw.values, x * c, x * s, y * c, y * s, (b.fov.values == 1) * 1.] + (ex or []); return np.column_stack(X)
def fit(b, p0, jit=0., ex=False, W=None):
    w = 1 / np.hypot(b.s.values, jit) * (np.sqrt(W) if W is not None else 1); s, c = np.sin(b.th.values), np.cos(b.th.values); E_ = [np.cos(k * b.th.values) for k in (2, 3)] + [np.sin(k * b.th.values) for k in (2, 3)] if ex else None
    def lin(p): X = model(b, np.exp(p[0]), p[1], p[2], E_); q = np.linalg.lstsq(X * w[:, None], b.w.values * w, rcond=None)[0]; return q, (b.w.values - X @ q)
    r = least_squares(lambda p: lin(p)[1] * w, [np.log(p0[0]), p0[1], p0[2]], bounds=([np.log(p0[0]) - .4, 0, p0[2] - 1], [np.log(p0[0]) + .4, .95, p0[2] + 1]), loss='soft_l1', f_scale=3., x_scale=[.01, .05, .05]); q, res = lin(r.x); A, B, F, G = q[5:9]; u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F; a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0))); return dict(ti=q[5:9], P=np.exp(r.x[0]), e=r.x[1], ph=r.x[2], a=a, inc=np.degrees(np.arccos(v / a ** 2)), plx=q[4], pm=(q[2], q[3]), res=res, chi=np.sqrt(np.mean((res * w) ** 2)))
def m2(a, plx, P, M1, f=0.):                                       # companion mass for light share f
    g = a / plx / (P / 365.25) ** (2 / 3); return brentq(lambda m: (m / (M1 + m) - f) * (M1 + m) ** (1 / 3) - g, .001, 5) * 1047.6
if __name__ == '__main__':
    for s in map(int, sys.argv[1:]):
        b = build.one(s).sort_values('t').reset_index(drop=True); r = K_.loc[s]; p0 = (r.period, r.eccentricity, r.t_periastron / r.period); f = fit(b, p0); mad = 1.4826 * np.median(abs(f['res'])); k = abs(f['res']) < 6 * max(mad, .1); b = b[k].reset_index(drop=True); f = fit(b, p0); j = 0.
        for j in np.arange(0, 2, .01):
            if np.sqrt(np.mean((f['res'] / np.hypot(b.s, j)) ** 2)) < 1: break
        f = fit(b, p0, j); g = np.r_[0, np.cumsum(np.diff(b.t.values) * 365.25 > 1)]; nv = g.max() + 1; M1 = mann(r.MK); print(f"\n{s} G {r.phot_g_mean_mag:.2f} transits {len(b)} visits {nv} span {np.ptp(b.t):.2f} yr, residual {np.std(f['res']):.3f} mas, extra noise {j:.2f}, mean error {b.s.median():.3f}")
        print('Gaia: P %.1f e %.3f a %.3f plx %.3f inc %.1f' % (r.period, r.eccentricity, r.semi_major_axis, r.parallax, r.inclination)); sh = lambda n, f: print(f"{n:16s} P {f['P']:.1f} e {f['e']:.3f} a {f['a']:.3f} plx {f['plx']:.3f} inc {f['inc']:.1f} | dark mass {m2(f['a'], f['plx'], f['P'], M1):.1f} M_J"); sh('own fit', f); sh('scan angle terms', fit(b, p0, j, True)); sh('DPAC span only', fit(b[b.t > -2.6].reset_index(drop=True), p0, j))
        for v in (0, 1): sh(f'telescope {v + 1}', fit(b[b.fov == v].reset_index(drop=True), p0, j))
        rng = np.random.default_rng(0); R = []
        for _ in range(100): q = fit(b, (f['P'], f['e'], f['ph']), j, W=np.bincount(rng.integers(0, nv, nv), minlength=nv)[g] + 1e-9); M = M1 * (1 + .03 * rng.normal()); R.append([q['P'], q['e'], q['a'], q['plx'], q['inc'], m2(q['a'], q['plx'], q['P'], M1), m2(q['a'], q['plx'], q['P'], M)])
        R = np.array(R); print('visit bootstrap  P %.1f+-%.1f e %.3f+-%.3f a %.3f+-%.3f plx %.3f+-%.3f inc %.1f+-%.1f' % sum(((x, y) for x, y in zip(R[:, :5].mean(0), R[:, :5].std(0))), ()), 'dark mass %.1f +- %.1f (orbit) +- %.1f (with 3%% host mass)' % (R[:, 5].mean(), R[:, 5].std(), R[:, 6].std()))
        for M in (.8, .9, 1, 1.1, 1.2, 1.311): print('  host x%.2f = %.3f Msun: %.1f M_J' % (M, M * M1, m2(f['a'], f['plx'], f['P'], M * M1)), end=';')
        print()
