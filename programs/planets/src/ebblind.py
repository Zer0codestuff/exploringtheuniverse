"""Blind search of eclipsing binaries (SMP=eb) or controls (SMP=ebc) with the ultracool pipeline. For inner periods above 0.8 d the inner orbit's own light wobble
(4 linear terms at the eclipse period) is part of the null model. usage: ebblind.py search nflips | inject n [| sids]   -> out/{SMP}_b.parquet, out/{SMP}_inj.parquet"""
import ucdblind as U; from ucdblind import *
def estar(s, b, r, **k):
    st = ustar(s, b, r, **k); p = getattr(r, 'pin', np.nan)
    if p == p and p > .8:
        a = 2 * np.pi * st.b.t.values * 365.25 / p; th = st.b.th.values; x = ext(st, np.column_stack([f(a) * g(th) for f in (np.cos, np.sin) for g in (np.sin, np.cos)])); st = x
    return st
def inj(a):
    """isotropic injections, 1 to 120 M_J, 100 to 3000 d; the true and the recovered inclination are kept"""
    s, r, b, nk = a; rng = np.random.default_rng(int(s) % 2 ** 31 + 5); o = []; b = b.reset_index(drop=True); M = r.M
    for _ in range(nk):
        P = np.exp(rng.uniform(np.log(100), np.log(3000))); m = np.exp(rng.uniform(0, np.log(120))); e = min(rng.beta(.87, 3.03), .85); inc = np.arccos(rng.uniform(-1, 1)); mm = m * MJS; aa = mm / (M + mm) * ((M + mm) * (P / 365.25) ** 2) ** (1 / 3) * r.plx; q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        try:
            st = estar(s, q, r, floor=FL, clip=7.); S = st.pg()[1][0]; i = S.argmax(); x = (s, r.G, r.plx, M, st.n, P, m, e, aa, inc, S[i]) + (np.nan,) * 6
            if S[i] > 12: f = st.orbit(365.25 / F[i]); x = x[:11] + (f['P'], mass(f['a'], f['plx'], f['P'], M) / MJS, f['e'], f['inc'], f['a'], acc(st).pg()[1][0].max())
            o.append(x)
        except Exception: pass
    return o
if __name__ == '__main__':
    U.ustar = estar; md, n = sys.argv[1], int(sys.argv[2]); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); g = cat(); J = [(s, g.loc[s], b, n) for s, b in t.groupby('sid') if s in g.index and len(b) >= 22]; np.random.default_rng(1).shuffle(J)
    if md == 'inject': b_ = pd.read_parquet(O + SMP + '_b.parquet'); ok = set(b_[b_.lfv > -2].sid); J = [j for j in J if j[0] in ok]
    if len(sys.argv) > 3: I = set(map(int, sys.argv[3:])); J = [j for j in J if j[0] in I]
    print(md, 'stars', len(J), flush=True); R = []; f = U.one if md == 'search' else inj
    with Pool(int(os.environ.get('NP', 4))) as p:
        for i, x in enumerate(p.imap_unordered(f, J, chunksize=2)):
            R += [x] if md == 'search' else x
            if i % 500 == 499: print(i, flush=True)
    R = pd.DataFrame(R) if md == 'search' else pd.DataFrame(R, columns='sid G plx M n P m e a inc S Pf mf ef incf af Sacc'.split())
    if md == 'search': print('errors', R.err.notna().sum() if 'err' in R else 0)
    if len(sys.argv) > 3: print(R.drop(columns='Z0', errors='ignore').T.to_string())
    else: R.to_parquet(O + SMP + ('_b.parquet' if md == 'search' else '_inj.parquet')); print(len(R))
