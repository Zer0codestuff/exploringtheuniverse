"""Do the stars move in velocity as Gaia's astrometric orbit says? DR4 epoch velocities against the predicted curve lambda * K1 * shape, one lambda for a group. The astrometric orbit leaves the sign of the velocity open: likelihood 0.5 [L(+) + L(-)].
Nulls: orbital phase moved by a random amount (same stars, epochs, errors), other star's velocities are not needed. -> out/candrvstack.csv    usage: candrvstack.py"""
import numpy as np, pandas as pd; O = 'programs/planets/out/'; D = 'data/planets/cand/'; w = pd.read_parquet(O + 'candfinal.parquet'); d = pd.read_parquet(D + 'epochrv.parquet')
d = d[d.rv_validity_flag & ~d.rv_assumed_sb2 & np.isfinite(d.radial_velocity + d.radial_velocity_error)]; d['t'] = d.obs_time_rv + d.obs_time_bary_corr.fillna(0) / 86400e9 - 2739.0  # days from J2017.5
def kep(M, e):
    E = M + e * np.sin(M)
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
def shape(t, P, tp, e, om, dphi=0.): nu = kep(2 * np.pi * (((t - tp) / P + dphi) % 1), e); return np.cos(nu + om) + e * np.cos(om)
G = {s: b for s, b in d.groupby('source_id') if len(b) >= 6}; w = w[w.index.isin(list(G))].copy(); P = w.period / 365.25; w['K'] = 29.785 * (w.semi_major_axis / w.parallax) / P * np.sin(np.radians(w.inclination)) / np.sqrt(1 - w.eccentricity ** 2)
def lin(s, dphi=0.):  # A = d2, B = d.m : chi2(k) = c - 2 k B + k^2 A, mean velocity free, errors scaled so that the scatter fits; dphi may be an array
    b = G[s]; r = w.loc[s]; v, e = b.radial_velocity.values, np.hypot(b.radial_velocity_error.values, .1); u = 1 / e ** 2; good = np.abs(v - np.median(v)) < 5 * np.maximum(e, 1.4826 * np.median(abs(v - np.median(v)))); v, u, t = v[good], u[good], b.t.values[good]; dphi = np.atleast_1d(dphi)
    m = shape(t[None], r.period, r.t_periastron, r.eccentricity, np.radians(r.arg_periastron), dphi[:, None]); v = v - (u * v).sum() / u.sum(); m = m - (m * u).sum(1, keepdims=True) / u.sum(); f = max(1., (u * v * v).sum() / (len(v) - 1)); return (m * m * u).sum(1) / f * r.K ** 2, (m * u * v).sum(1) / f * r.K, f, len(v)
def ll(L, A, B): x = L[:, None] * B[None]; return (np.logaddexp(x, -x) - np.log(2) - .5 * L[:, None] ** 2 * A[None]).sum(1)
L = np.linspace(0, 4, 401); NS = 1000
def rep(lab, x):
    A, B = x.A.values, x.B.values; z = ll(L, A, B); p = np.exp(z - z.max()); p /= p.sum(); c = p.cumsum(); q = L[[np.searchsorted(c, y) for y in (.025, .16, .5, .84, .975)]]; l0 = (np.logaddexp(NB[x.index].values, -NB[x.index].values) - np.log(2) - .5 * NA[x.index].values).sum(1); o = ll(np.array([1.]), A, B)[0]; a = ((B ** 2 / A)).sum()
    print('%-34s %4d stars, expected S/N %5.1f, lambda %.2f (%.2f to %.2f; 95%% %.2f to %.2f), ln L(1)/L(0) %.1f; %d shifted phases: median %.1f, 99%% %.1f, max %.1f | without the 5 strongest stars %.1f' % (lab, len(x), np.sqrt(A.sum()), q[2], q[1], q[3], q[0], q[4], o, NS, np.median(l0), np.quantile(l0, .99), l0.max(), ll(np.array([1.]), *(lambda y: (y.A.values, y.B.values))(x.sort_values('A').iloc[:-5]))[0]))
if __name__ == '__main__':
    X = pd.DataFrame({s: [np.ravel(q)[0] for q in lin(s)] for s in w.index}, index=['A', 'B', 'vf', 'vn']).T; w = w.join(X); w['snr'] = np.sqrt(w.A); w['lam'] = w.B.abs() / w.A; w[['K', 'A', 'B', 'vf', 'vn', 'snr', 'lam']].to_csv(O + 'candrvstack.csv'); rng = np.random.default_rng(1)
    kn = w.nasa.fillna('').astype(str).str.len() > 0; FL = pd.read_parquet(O + 'candflags.parquet').reindex(w.index); s = FL.planet == True; kn = FL.known == True; gd = (w.vf < 4) & (w.period < 2000) & (w.eccentricity < .7); u0 = gd & (s | ((w.verdict == 'single') & w.mp.between(13, 80)) | (w.verdict == 'pair')); N = {q: lin(q, rng.uniform(0, 1, NS))[:2] for q in w.index[u0]}; NA = pd.DataFrame({q: v[0] for q, v in N.items()}); NB = pd.DataFrame({q: v[1] for q, v in N.items()})
    PN = {lab: (np.logaddexp(NB[w.index[u]].values, -NB[w.index[u]].values) - np.log(2) - .5 * NA[w.index[u]].values).sum(1) for lab, u in (('planets', s & gd), ('new', s & gd & ~kn))}; pd.DataFrame(PN).to_csv(O + 'candrvnull.csv', index=False, float_format='%.3f')
    bd = (w.verdict == 'single') & w.mp.between(13, 80) & gd
    for lab, u in (('planets', s & gd), ('planets, known', s & gd & kn), ('planets, new', s & gd & ~kn), ('planets, new, P < 1200 d', s & gd & ~kn & (w.period < 1200)), ('single, 13 to 80 M_J', bd), ('the same, orbit confirmed', bd & (w.orbit_ok == 'yes')), ('the same, not confirmed', bd & (w.orbit_ok != 'yes')), ('pairs', (w.verdict == 'pair') & gd)): rep(lab, w[u])
    y = w[s & gd & (w.snr > 1.5)]; print('one by one, expected S/N above 1.5:', len(y), 'with lambda within 2 s of 1:', (abs(y.lam - 1) * y.snr < 2).sum(), 'beyond:', y[abs(y.lam - 1) * y.snr >= 2][['mp', 'period', 'K', 'snr', 'lam', 'nasa']].round(2).to_string())
    y = w[bd & (w.snr > 3)].sort_values('snr', ascending=False); print(y[['phot_g_mean_mag', 'mp', 'period', 'eccentricity', 'significance', 'K', 'snr', 'lam', 'vf', 'orbit_ok', 'pexo']].round(2).to_string())
