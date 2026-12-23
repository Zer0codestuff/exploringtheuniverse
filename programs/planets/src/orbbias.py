"""What velocity amplitude should REAL orbits show? Companions with a wide range of period (to 50,000 d), mass and eccentricity are put into the raw epochs of quiet FGK stars, the orbit is searched and fitted without knowing the truth, and the true velocity curve is projected on the one predicted from the fit: lam = <v_true v_fit> / <v_fit^2>.
lam = 1 for a perfect orbit, smaller where noise or a wrong period makes the orbit too large. Also the null: no companion (false orbits, lam = 0).    usage: SMP=fgk NP=2 [PR=100,50000 (period range) MR=2,600 (mass range, M_J) OUT=name] orbbias.py n_per_star [n_stars]  -> out/orbbias.parquet"""
from ucdblind import *; from gdr4.fit import campbell
PR = [float(x) for x in os.environ.get('PR', '100,50000').split(',')]; MR = [float(x) for x in os.environ.get('MR', '2,600').split(',')]; OUT = os.environ.get('OUT', 'orbbias.parquet')
def ti(a, inc, om, Om): return a * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * np.cos(inc), np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * np.cos(inc), -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * np.cos(inc), -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * np.cos(inc)])
def vel(t, P, e, ph, a_au, inc, om):                                # km/s, t in yr from J2017.5
    M = np.mod(2 * np.pi * (t * 365.25 / P - ph), 2 * np.pi); E = kepler(M, e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); return 29.785 * a_au / (P / 365.25) * np.sin(inc) / np.sqrt(1 - e * e) * (np.cos(nu + om) + e * np.cos(om))
def sig(st, y, q):
    X, y_, er, m = st.aug(y); b = pd.concat([st.b, st.b.iloc[:m]], ignore_index=True); Z = np.ones((len(b), 1)); Z[len(b) - m:] = 0; T = q['p'][-4:]; k = lambda x: (kcols(b, np.exp(x[0]), np.clip(x[1], 0, .97), x[2]) * Z) @ T; x0 = np.array([np.log(q['P']), q['e'], q['ph']]); h = np.array([1e-3, 1e-3 if q['e'] < .9 else -1e-3, 1e-3])
    J = np.column_stack([X, kcols(b, q['P'], q['e'], q['ph']) * Z] + [(k(x0 + np.eye(3)[i] * h[i]) - k(x0 - np.eye(3)[i] * h[i])) / (2 * h[i]) for i in range(3)]) / er[:, None]; s = np.sqrt((J ** 2).sum(0)); s[s == 0] = 1; C = np.linalg.pinv((J / s).T @ (J / s), rcond=1e-12) / np.outer(s, s); n = X.shape[1]; g = np.zeros(4)
    for i in range(4): d = np.zeros(4); d[i] = 1e-4 * q['a']; g[i] = (campbell(*(T + d))[0] - campbell(*(T - d))[0]) / (2 * d[i])
    C4 = C[n:n + 4, n:n + 4]; return np.sqrt(max(g @ C4 @ g, 0)), np.sqrt(C[n + 5, n + 5]), np.sqrt(C[n + 4, n + 4]) * q['P']
def inj2(a):
    s, r, b, nk = a; rng = np.random.default_rng(int(s) % 2 ** 31 + 11); o = []; b = b.reset_index(drop=True)
    for j in range(nk):
        P = np.exp(rng.uniform(np.log(PR[0]), np.log(PR[1]))); m = np.exp(rng.uniform(np.log(MR[0]), np.log(MR[1]))); e = rng.uniform(0, .95); inc = np.arccos(rng.uniform(-1, 1)); om, Om = rng.uniform(0, 2 * np.pi, 2); ph = rng.uniform(); M = rng.uniform(.6, 1.2); plx = np.exp(rng.uniform(np.log(1.5), np.log(40))); null = j % 5 == 4
        mm = m * MJS; au = 0. if null else mm / (M + mm) * ((M + mm) * (P / 365.25) ** 2) ** (1 / 3); q = b.copy(); q['w'] = b.w + orb(b, P, e, au * plx, inc, om, Om, ph)
        if null:                                                    # noise with the visits shuffled in sign, no companion
            d = q.t.values * 365.25; i_ = np.argsort(d); g = np.zeros(len(d), int); g[i_] = np.r_[0, np.cumsum(np.diff(d[i_]) > 1.)]
        try:
            st = ustar(s, q, r, floor=FL, clip=7.)
            if null: res = st.fit()[2]; dd = st.b.t.values * 365.25; i_ = np.argsort(dd); g = np.zeros(len(dd), int); g[i_] = np.r_[0, np.cumsum(np.diff(dd[i_]) > 1.)]; st.y0 = st.y0 - res + res * rng.choice([-1, 1], g.max() + 1)[g]
            S = st.pg()[1][0]; i = S.argmax(); x = dict(sid=s, G=r.G, null=null, M=M, plx=plx, P=P, m=0. if null else m, e=e, inc=inc, a=au * plx, S=S[i], n=st.n)
            if S[i] > 12:
                f = st.orbit(365.25 / F[i]); sa, se, sp = sig(st, None, f); c, h_ = f['om'], f['Om']; ih, wh, Oh = np.radians(f['inc']), np.radians(f['om']), np.radians(f['Om']); t = st.b.t.values; t = t[rng.random(len(t)) < .6]; vf = vel(t, f['P'], f['e'], f['ph'], f['a'] / plx, ih, wh); vt = vel(t, P, e, ph, au, inc, om) if not null else 0 * t
                vf = vf - vf.mean(); vt = vt - vt.mean(); L = (vt * vf).sum() / (vf ** 2).sum(); flip = np.cos(Oh - Om) < 0; L = -L if flip else L; x.update(Pf=f['P'], ef=f['e'], af=f['a'], incf=f['inc'], sa=sa, se=se, sP=sp, mf=mass(f['a'], plx, f['P'], M) / MJS, lam=L, rho=(vt * vf).sum() / np.sqrt((vt ** 2).sum() * (vf ** 2).sum() + 1e-30), Kf=vf.std(), Kt=vt.std(), rr=np.sqrt(((f['r'] / st.e0) ** 2).mean()))
            o.append(x)
        except Exception as ex: o.append(dict(sid=s, err=repr(ex)[:80]))
    return o
if __name__ == '__main__':
    n = int(sys.argv[1]); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); g = cat(); b_ = pd.read_parquet(O + SMP + '_b.parquet'); ok = set(b_[(b_.lfv > -2)].sid); J = [(s, g.loc[s], b, n) for s, b in t.groupby('sid') if s in g.index and len(b) >= 40 and s in ok]; np.random.default_rng(1).shuffle(J); J = J[:int(sys.argv[2])] if len(sys.argv) > 2 else J; print('stars', len(J), flush=True); R = []; t0 = time.time() if 'time' in globals() else 0
    with Pool(int(os.environ.get('NP', 2))) as p:
        for i, x in enumerate(p.imap_unordered(inj2, J, chunksize=2)):
            R += x
            if i % 100 == 99: print(i + 1, flush=True); pd.DataFrame(R).to_parquet(O + OUT)
    R = pd.DataFrame(R); R.to_parquet(O + OUT); print('errors', R.err.notna().sum() if 'err' in R else 0, R.err.dropna().head(3).tolist() if 'err' in R else ''); print(len(R), R.lam.notna().sum()); print('BIAS DONE')
