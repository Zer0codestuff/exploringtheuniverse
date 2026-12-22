"""Raw-epoch test of the 14 DPAC white dwarf companion candidates (arXiv:2612.15775 Table 2). Models, all with exact second-order motion and no velocity prior:
A five parameters; B A + speed change along the proper motion (perspective, 1 parameter = radial velocity); C A + free acceleration (2); then an orbit at the catalogue period (P +- 4 sigma, all e and phases) on top of A, B, C;
visit-level sign-flip null for the orbit at that period and for a blind circular search 1.5 to 3000 d. -> out/wd14.csv"""
import sys; sys.path.insert(0, 'programs/planets/src'); from occ import *; from pl import *
N = {2349916559152267008: 'LHS 1126', 2552928187080872832: 'van Maanen 2', 5867776696271127424: 'VVV J1411-5920', 5009694457291031168: 'MCT 0128-3846', 5685624040829463552: 'EC 09395-1518', 643183348419998336: 'PG 0945+246', 2098419251579450880: '2MASS J1840+3950', 2966010445031835520: 'GALEX J0546-2034', 6471102606408911360: 'L 279-25', 2055988582479610240: 'DR4 2055988', 5911567667393548288: 'GALEX J1756-6120', 2707796667595813248: 'LP 579-33', 1711005951573009792: 'EGGR 199', 470826482637310848: 'Stein 2051 B'}
def kep(t, P, e, ph):
    M = 2 * np.pi * (t * 365.25 / P + ph); E = M + e * np.sin(M)
    for _ in range(30): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
def main(s):
    g = pd.read_parquet(O + 'wd14_src.parquet').set_index('source_id').loc[s]; b = pd.concat([pd.read_parquet(O + f, filters=[('sid', '==', s)]) for f in ('trwd.parquet', 'trwdf.parquet', 'trwd14.parquet')]).drop_duplicates('tid'); pl_ = g.parallax if g.parallax == g.parallax else 181.3; r = pd.Series(dict(G=g.phot_g_mean_mag, C=g.bp_rp, rv=np.nan, ra=g.ra, dec=g.dec, plx=pl_)); st = star(s, b, r); t, th = st.b.t.values, st.b.th.values; sn, cs = np.sin(th), np.cos(th); e = st.e0; y = st.y0 / e; p = st.p; pi, mu = p[2], np.hypot(p[3], p[4]); X = st.X[:, :5]; H = .5 * t ** 2; u = np.array(p[3:5]) / mu
    MD = {'A': X, 'B': np.column_stack([X, H * (sn * u[0] + cs * u[1])]), 'C': np.column_stack([X, H * sn, H * cs])}; o = dict(name=N[s], sid=s, G=g.phot_g_mean_mag, plx=pi, mu=mu, n=len(y), rv_cat=g.radial_velocity); d = np.sort(t); v = np.searchsorted(d[np.r_[True, np.diff(d) * 365.25 > 1]], t, side='right'); o['nv'] = v.max(); W = {k: x / e[:, None] for k, x in MD.items()}
    for k, w in W.items(): q, _, _, _ = np.linalg.lstsq(w, y, rcond=None); o['c' + k] = ((y - w @ q) ** 2).sum(); cov = np.linalg.pinv(w.T @ w); o.update({'accpm': 1e3 * q[5], 'e_accpm': 1e3 * cov[5, 5] ** .5} if k == 'B' else {'accE': 1e3 * q[5], 'accN': 1e3 * q[6], 'e_accE': 1e3 * cov[5, 5] ** .5, 'e_accN': 1e3 * cov[6, 6] ** .5} if k == 'C' else {})
    o['rv_persp'] = -o['accpm'] / (2.0457 * pi / 1e3 * mu / 1e3); o['e_rv'] = o['e_accpm'] / (2.0457 * pi / 1e3 * mu / 1e3); n = [pd.read_parquet(O + f'nss_{x}.parquet') for x in ('two_body_orbit', 'multiple_orbits', 'two_body_orbit_supp')]; n = [pd.read_parquet(O + 'wd14_nss_two_body_orbit.parquet')] + n; n = [x[x.source_id == s] for x in n]; q = pd.concat([x for x in n if len(x)]).iloc[0] if any(len(x) for x in n) else None
    if q is not None:
        o.update(P=q.period, eP=q.period_error, a_cat=q.semi_major_axis, sig_cat=q.significance, type=q.solution_type); sP = max(min(q.period_error, .1 * q.period), 2e-4 * q.period) if q.period_error < 1e3 else 2e-3 * q.period; Ps = q.period + sP * np.linspace(-4, 4, 17); B = []
        for P in Ps:
            for ec in (0, .2, .4, .6, .75, .87):
                for ph in np.arange(0, 1, 1 / (16 if ec > .5 else 8)) if ec else (0.,): x_, y_ = kep(t, P, ec, ph); B.append(np.column_stack([sn * x_, cs * x_, sn * y_, cs * y_]) / e[:, None])
        B = np.stack(B); rng = np.random.default_rng(0)
        for k, w in W.items():
            Q = np.linalg.qr(w)[0]; R = y - Q @ (Q.T @ y); Z = np.vstack([R, R * rng.choice([-1, 1], (1000, v.max() + 1))[:, v]]); Z = Z - (Z @ Q) @ Q.T; best = np.full(len(Z), 0.); c0 = (Z ** 2).sum(1)
            for i in range(0, len(B), 200): A = B[i:i + 200]; A = A - np.einsum('nk,fkj->fnj', Q, np.einsum('nk,fnj->fkj', Q, A)); U = np.linalg.svd(A, full_matrices=False); best = np.maximum(best, ((np.einsum('fnk,mn->fmk', np.where(U[1][:, None] > 1e-6 * U[1][:, :1, None], U[0], 0), Z)) ** 2).sum(-1).max(0))
            f = best / c0; o['orb' + k] = c0[0] - best[0]; o['p' + k] = np.mean(f[1:] >= f[0])
    f = 365.25 / np.geomspace(1.5, 3000, 9000); f = np.linspace(365.25 / 3000, 365.25 / 1.5, 9000); k = 'C'; Q = np.linalg.qr(W[k])[0]; R = y - Q @ (Q.T @ y); rng = np.random.default_rng(1); Z = np.vstack([R, R * rng.choice([-1, 1], (300, v.max() + 1))[:, v]]); Z = Z - (Z @ Q) @ Q.T; c0 = (Z ** 2).sum(1); best = np.zeros(len(Z)); bp = 0
    for i in range(0, len(f), 300): a = 2 * np.pi * np.outer(f[i:i + 300], t); A = np.stack([cs * np.cos(a), sn * np.cos(a), cs * np.sin(a), sn * np.sin(a)], -1) / e[:, None]; A = A - np.einsum('nk,fkj->fnj', Q, np.einsum('nk,fnj->fkj', Q, A)); U = np.linalg.svd(A, full_matrices=False)[0]; D = (np.einsum('fnk,mn->fmk', U, Z) ** 2).sum(-1); j = D[:, 0].argmax(); bp = 365.25 / f[i + j] if D[j, 0] > best[0] else bp; best = np.maximum(best, D.max(0))
    x = best / c0; o['blindP'], o['blind_d'], o['blind_p'] = bp, best[0], np.mean(x[1:] >= x[0]); return o
if __name__ == '__main__':
    with Pool(int(os.environ.get('NP', 4))) as p: R = pd.DataFrame(p.map(main, list(N), chunksize=1))
    R.to_csv(O + 'wd14.csv', index=False); c = R.columns
    print(R[['name', 'G', 'plx', 'mu', 'n', 'nv', 'rv_cat', 'cA', 'cB', 'cC', 'accpm', 'e_accpm', 'rv_persp', 'e_rv', 'accE', 'accN']].round(1).to_string()); print(R[['name', 'type', 'P', 'eP', 'a_cat', 'sig_cat', 'cA', 'orbA', 'pA', 'cB', 'orbB', 'pB', 'cC', 'orbC', 'pC', 'blindP', 'blind_d', 'blind_p']].round(3).to_string())
