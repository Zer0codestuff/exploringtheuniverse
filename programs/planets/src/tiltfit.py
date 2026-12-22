"""Raw-epoch refit of the outer orbits of eclipsing binaries, with and without the inner orbit's light wobble. usage: [TF=ctl NP=2] tiltfit.py build | run  (TF=ctl: the matched non-eclipsing orbits, outputs trtiltctl, tiltfitctl) -> data/planets/eb/trtilt.parquet, out/tiltfit.parquet"""
import os, sys; os.environ['SMP'] = 'ebc'; sys.path.insert(0, 'programs/planets/src'); from ucdblind import *; import build
from astropy_healpix import HEALPix; from astropy import units as u
HP = HEALPix(nside=4096, order='nested')
def pos(s): lo, la = HP.healpix_to_lonlat(int(s) >> 35); return lo.to_value(u.deg), la.to_value(u.deg)
def err(st, q):
    """formal inclination and size errors from the Kepler Jacobian (P, e, phase, 4 Thiele-Innes, nuisance), noise scaled"""
    b = st.b; P0, e0, ph0 = q['P'], min(max(q['e'], 1e-3), .89), q['ph']; f = lambda P, e, ph: kcols(b, P, e, ph); K = f(P0, e0, ph0); ti = q['p'][-4:]; J = [(f(P0 * 1.0005, e0, ph0) - K) @ ti / (P0 * .0005), (f(P0, e0 + 1e-3, ph0) - K) @ ti / 1e-3, (f(P0, e0, ph0 + 1e-3) - K) @ ti / 1e-3]
    A = np.column_stack([K] + J + [st.X]) / st.e0[:, None]; k = np.r_[np.zeros(7), st.prior]; N = A.T @ A + np.diag(k ** 2); C = np.linalg.pinv(N) * max(1, q['chi'] / max(st.n - st.np - 7, 1)); rng = np.random.default_rng(0)
    T = rng.multivariate_normal(ti, C[:4, :4], 300); v = np.array([campbell(*t)[:2] for t in T]); i = np.radians(v[:, 1]); c = np.cos(i); return np.std(c), np.std(v[:, 0]), np.sqrt(C[4, 4])
def one(a):
    s, r, b = a
    try:
        ra, de = pos(s); nu = np.nanmedian(b.nu.astype(float)); C = 3 + 2 * (np.interp(nu, NU[0], NU[1]) - 1.15); st = Star(b, np.clip(C, 1, 6), np.nan, ra, de, cal=CALU['c0'], K=KU, floor=FL, clip=7.); o = dict(sid=s, n=st.n)
        th, t = st.b.th.values, st.b.t.values * 365.25; w = 2 * np.pi * t / r.pin; xi = ext(st, np.column_stack([f(w) * g(th) for f in (np.cos, np.sin) for g in (np.sin, np.cos)]))
        for tag, y in (('0', st), ('i', xi)):
            q = y.orbit(r.period); c0 = y.fit()[3]; S = (y.n - y.np - 7) / 2 * np.log(c0 / q['chi']); ec, ea, eP = err(y, q); o.update({f'P{tag}': q['P'], f'e{tag}': q['e'], f'a{tag}': q['a'], f'ci{tag}': np.cos(np.radians(q['inc'])), f'eci{tag}': ec, f'ea{tag}': ea, f'eP{tag}': eP, f'plx{tag}': q['plx'], f'S{tag}': S, f'chi{tag}': q['chi'], f'c0{tag}': c0})
        # inner wobble with the outer orbit in the model: its size and significance
        K = kcols(xi.b, o['P0'], min(max(o['e0'], 1e-3), .89), st.orbit(r.period)['ph']); m0 = st.fit(K)[3]; pi, Ci, _, m1 = xi.fit(K); ti = pi[xi.X.shape[1] - 4:xi.X.shape[1]]; ain, iin, _, Omi = campbell(ti[1], ti[0], ti[3], ti[2]); o.update(Sin=(st.n - st.np - 11) / 2 * np.log(m0 / m1), ain=ain, ciin=np.cos(np.radians(iin)), Omin=Omi); return o
    except Exception as ex: return dict(sid=s, err=repr(ex)[:80])
E_ = pd.read_parquet('data/planets/eb/ebsel.parquet', columns=['source_id', 'bp_rp']).set_index('source_id').bp_rp; T_ = pd.read_parquet(O + 'treb.parquet', columns=['sid', 'nu']).groupby('sid').nu.median(); Z = pd.concat([E_, T_], axis=1).dropna(); Z = Z[(Z.nu > 1.1) & (Z.nu < 1.9)]; bb = np.arange(1.2, 1.85, .03); NU = (bb + .015, [np.nanmedian(np.r_[Z.bp_rp[(Z.nu > x) & (Z.nu < x + .03)], np.nan]) for x in bb]); k_ = np.isfinite(NU[1]); NU = (NU[0][k_], np.array(NU[1])[k_])
if __name__ == '__main__':
    CT = os.environ.get('TF') == 'ctl'; F_ = 'data/planets/eb/' + ('trtiltctl' if CT else 'trtilt') + '.parquet'; g = pd.read_parquet('data/planets/eb/' + ('tiltctl' if CT else 'tiltsel') + '.parquet').drop_duplicates('source_id').set_index('source_id')
    if sys.argv[1] == 'build':
        with Pool(int(os.environ.get('NP', 4))) as p: r = [x for x in p.imap(build.one, g.index.values, chunksize=20) if x is not None]
        r = pd.concat(r, ignore_index=True); r.to_parquet(F_); print(r.sid.nunique(), len(r)); sys.exit()
    t = pd.read_parquet(F_).drop_duplicates(['sid', 'tid']); J = [(s, g.loc[s], b) for s, b in t.groupby('sid') if len(b) > 25]; J = J[:int(sys.argv[2])] if len(sys.argv) > 2 else J
    with Pool(int(os.environ.get('NP', 4))) as p: R = pd.DataFrame(p.map(one, J, chunksize=8))
    R.to_parquet(O + ('tiltfitctl' if CT else 'tiltfit') + '.parquet'); print(len(R), R.err.notna().sum() if 'err' in R else 0)
