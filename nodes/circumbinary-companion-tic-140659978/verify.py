"""Re-derives the headline numbers for the companion of TIC 140659978 (Gaia DR4 4653000064764423040).
python verify.py          about 3 minutes, uses the tables in data/ (Gaia transits, Gaia photometry, eclipse times measured in TESS)
python verify.py --raw    also downloads the raw Gaia epochs (DataLink) and repeats the orbit test without our calibration
needs numpy, scipy, pandas, rebound"""
import os, sys, numpy as np, pandas as pd; from scipy.optimize import least_squares
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); D = H + '/data/'; from threebody import model
MJ = 1047.6; PLX = 5.2139; BAD = []
def check(name, v, lo, hi): ok = lo <= v <= hi; BAD.extend([] if ok else [name]); print(('ok   ' if ok else 'FAIL ') + '%-62s %.4g  [%g, %g]' % (name, v, lo, hi), flush=True)
# 1. which star eclipses: Gaia resolves the pair that TESS blends
e = pd.read_csv(D + 'eclipse_times.csv'); p, s = e[e.eclipse == 'primary'], e[e.eclipse == 'secondary']; P0, T0 = 9.440098, p.t_btjd.iloc[50]; n = np.round((p.t_btjd - T0) / P0); P, T = np.polyfit(n, p.t_btjd, 1); x2 = (((s.t_btjd - T) / P) % 1).median()
check('inner period [d]', P, 9.44009, 9.44011)
for nm, lo, hi in (('target', .35, .45), ('neighbour', -.02, .02)):
    g = pd.read_csv(D + f'gaia_photometry_{nm}.csv'); ph = ((g.t_btjd - T) / P + .5) % 1 - .5; dm = g.g_mag - g.g_mag.median(); check(f'{nm}: Gaia G drop at primary eclipse [mag]', dm[abs(ph) < .004].mean(), lo, hi); check(f'{nm}: Gaia G drop at secondary eclipse [mag]', dm[abs(ph - x2 + (ph < -.3)) < .004].mean() if nm == 'target' else dm[abs((ph - x2 + .5) % 1 - .5) < .004].mean(), .2 if nm == 'target' else -.02, .3 if nm == 'target' else .02)
# 2. Gaia alone: circular-orbit search with a visit-level null
t = pd.read_csv(D + 'gaia_transits.csv'); X = t[[c for c in t if c[0] == 'x' and c[1:].isdigit()]].values; W = 1 / t.err_mas.values; pri = np.array([0, 0, 0, 0, 0, 1 / 60, 1 / .3, 100, 0, 0, 0, 0]); Pm = np.diag(pri)[pri > 0]; m = len(Pm); Xa = np.vstack([X * W[:, None], Pm]); Q = np.linalg.qr(Xa)[0]; y = np.r_[t.w_mas.values * W, np.zeros(m)]; y0 = y - Q @ (Q.T @ y); N = len(t); d = t.t_yr.values * 365.25
sn, cs = np.sin(t.scan_angle.values), np.cos(t.scan_angle.values)
def kep(P, e, tp):
    M = np.mod(2 * np.pi * (d - tp) / P, 2 * np.pi); E = M + e * np.sin(M)
    for _ in range(40): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
def proj(K): K = np.vstack([K * W[:, None], np.zeros((m, K.shape[1]))]); return K - Q @ (Q.T @ K)
def gain(K, r): b, c = np.linalg.lstsq(K, r, rcond=None)[0], (r ** 2).sum(); return (N - 5 - 4 - 4) / 2 * np.log(c / ((r - K @ b) ** 2).sum())
F = np.arange(1 / 6000, 1 / 20, 1 / 6 / 2010); C = [proj(np.column_stack([cs * np.cos(2 * np.pi * f * d), sn * np.cos(2 * np.pi * f * d), cs * np.sin(2 * np.pi * f * d), sn * np.sin(2 * np.pi * f * d)])) for f in F]; U = [np.linalg.svd(c, full_matrices=False)[0] for c in C]
def peak(r): c = (r ** 2).sum(); g = np.array([((u.T @ r) ** 2).sum() for u in U]); k = g.argmax(); return (N - 13) / 2 * np.log(c / (c - g[k])), 1 / F[k]
S, Pg = peak(y0); check('Gaia: orbit statistic S', S, 27, 33); check('Gaia: best circular period [d]', Pg, 900, 1050); o = np.argsort(d); g = np.zeros(N, int); g[o] = np.r_[0, np.cumsum(np.diff(d[o]) > 1)]; rng = np.random.default_rng(0); Z = []
for _ in range(300): r = y0.copy(); r[:N] *= rng.choice([-1, 1], g.max() + 1)[g]; r -= Q @ (Q.T @ r); Z.append(peak(r)[0])
Z = np.array(Z); be = Z.std() * 6 ** .5 / np.pi; mu = Z.mean() - .5772 * be; check('Gaia: log10 false-alarm probability, whole visits flipped', np.log10(-np.expm1(-np.exp(-(S - mu) / be))), -9, -4)
# 3. TESS alone: period scan of the primary eclipse times, 50 to 4000 d
r0 = (p.t_btjd - T - P * n).values * 86400; k = p.err_s.values < 60; tt, r0, er = p.t_btjd.values[k], r0[k], np.hypot(p.err_s.values[k], 30); B = [np.ones(k.sum()), (tt - 2700) / 1000]
def c2(P_): A = np.column_stack(B + ([np.cos(2 * np.pi * tt / P_), np.sin(2 * np.pi * tt / P_)] if P_ else [])) / er[:, None]; q = np.linalg.lstsq(A, r0 / er, rcond=None)[0]; return ((r0 / er - A @ q) ** 2).sum()
G = np.geomspace(50, 4000, 600); c = np.array([c2(x) for x in G]); check('TESS: best timing period, 50 to 4000 d scanned', G[c.argmin()], 930, 1030); check('TESS: chi2 drop of that sinusoid', c2(0) - c.min(), 150, 260)
# 4. three-body fit of the eclipse times alone, then together with Gaia
p, s = p[p.err_s < 60], s[s.err_s < 100]; tp, ts = p.t_btjd.values, s.t_btjd.values; ep, es = np.hypot(p.err_s.values, 25) / 86400, np.hypot(s.err_s.values, 35) / 86400
def tim(q, i3=90., dO=0.):
    if not (0 < q[0] < 1 and np.hypot(q[2], q[3]) < .9 and 100 < q[1] < 6000 and np.hypot(q[5], q[6]) < .6): return np.full(len(tp) + len(ts), 50.)
    a, b = model([*q[:7], P0 + q[7] / 1e5, T0 + q[8] / 1e3], .95, .70, tp, ts, i3, dO); return np.r_[a / ep, b / es]
def ast(q, i3, Om):
    m3, P_, e_ = q[0], q[1], np.hypot(q[2], q[3]); w = np.arctan2(q[3], q[2]) + np.pi; a = (P_ / 365.25) ** (2 / 3) * (1.65 + m3) ** (1 / 3) * m3 / (1.65 + m3) * PLX; ci = np.cos(np.radians(i3)); x, z = kep(P_, e_, q[4] - 936.875)
    A, Bb, Ff, Gg = a * (np.cos(w) * np.cos(Om) - np.sin(w) * np.sin(Om) * ci), a * (np.cos(w) * np.sin(Om) + np.sin(w) * np.cos(Om) * ci), a * (-np.sin(w) * np.cos(Om) - np.cos(w) * np.sin(Om) * ci), a * (-np.sin(w) * np.sin(Om) + np.cos(w) * np.cos(Om) * ci)
    v = proj((cs * (A * x + Ff * z) + sn * (Bb * x + Gg * z))[:, None])[:, 0]; return y0 - v
X9 = [.01, 20, .1, .1, 40, .001, .02, 1, 1]; J = pd.read_csv(D + 'posterior_joint.csv')
const = sum(((lambda A, z: z - A @ np.linalg.lstsq(A, z, rcond=None)[0])(np.column_stack([np.ones(len(u)), np.round((u - u[0]) / P0)]) / w[:, None], (u - u[0]) / w) ** 2).sum() for u, w in ((tp, ep), (ts, es)))
f = min((least_squares(tim, [.02, P_, e_ * np.cos(w), e_ * np.sin(w), tq, -.0415, .17, 0, 0], x_scale=X9, max_nfev=80) for P_, e_, w, tq in ((1000, .6, 3.2, 2800), (1000, .6, 0., 2850), (1100, .5, 3., 2750), (900, .5, 0., 2880))), key=lambda f: f.cost); q = f.x
check('TESS alone: chi2, constant periods', const, 590, 605); check('TESS alone: chi2, three-body fit', 2 * f.cost, 245, 262); check('TESS alone: companion mass [M_J], broad minimum', q[0] * MJ, 9, 25); check('TESS alone: outer period [d]', q[1], 930, 1100); check('TESS alone: eccentricity', np.hypot(q[2], q[3]), .55, .75)
rj = lambda v: np.r_[tim(v[:9], v[9], v[10] * 100), ast(v, v[9], v[11])]; f = min((least_squares(rj, v, x_scale=X9 + [10, .3, .5], max_nfev=80) for v in ([.013686, 950.5086, .67798, .02508, 2877.2708, -.041394, .22222, -1.2517, -.29166, 95.1217, -.06743, -.97003], [.014931, 955.3441, .66387, -.11567, 2865.4386, -.041693, .18913, -1.10335, -.34324, 88.3295, .15906, 5.30858])), key=lambda f: f.cost); q = f.x; nt = len(tp) + len(ts)
check('joint fit: chi2 of the eclipse times', (f.fun[:nt] ** 2).sum(), 245, 262); check('joint fit: chi2 of Gaia (no orbit: %.0f)' % (y0 ** 2).sum(), (f.fun[nt:] ** 2).sum(), 33, 45); check('joint fit: companion mass [M_J]', q[0] * MJ, 12, 20)
# 5. posterior
e3 = np.hypot(J.ecosw, J.esinw); i3 = np.radians(J.i3_deg); tilt = np.degrees(np.arccos(np.sin(i3) * np.cos(np.radians(J.dnode_100deg * 100)))); a3 = (J.Mbin + J.m3_msun) ** (1 / 3) * (J.P_d / 365.25) ** (2 / 3)
for nm, v, lo, hi in (('mass [M_J]', J.m3_msun * MJ, 14, 16.5), ('period [d]', J.P_d, 945, 957), ('eccentricity', e3, .66, .71), ('semi-major axis [au]', a3, 2.2, 2.35), ('periastron distance [au]', a3 * (1 - e3), .66, .77), ('tilt between the orbits [deg]', tilt, 12, 19)): u = np.percentile(v, [2.5, 16, 84, 97.5]); check('posterior ' + nm + ' (68%%: %.3g to %.3g, 95%%: %.3g to %.3g)' % (u[1], u[2], u[0], u[3]), v.median(), lo, hi)
K = 28.4329 * J.m3_msun * MJ * np.sin(i3) / np.sqrt(1 - e3 ** 2) * (J.Mbin + J.m3_msun) ** (-2 / 3) * (J.P_d / 365.25) ** (-1 / 3); check('predicted velocity amplitude of the binary [km/s]', K.median() / 1000, .24, .36)
u = np.percentile(J.tperi_btjd % 1 * 0 + J.tperi_btjd + 2 * J.P_d, [16, 50, 84]); print('     next periastron BTJD %.0f (%.0f to %.0f)' % (u[1], u[0], u[2]))
if '--raw' in sys.argv:
    import raw; raw.run(check)
print('ALL PASSED' if not BAD else 'FAILED: ' + '; '.join(BAD)); sys.exit(bool(BAD))
