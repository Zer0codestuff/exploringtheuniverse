"""Ultracool blind search. ucdblind.py search|inject [n]. search -> out/ucd_b.parquet (visit-level null, Kepler fit, scan-angle and acceleration tests, each telescope); inject -> out/ucd_inj.parquet"""
from ucdbase import *; from inject import orb
def ext(st, ex): x = Star.__new__(Star); x.__dict__.update(st.__dict__); x.X = np.column_stack([st.X, ex]); x.prior = np.r_[st.prior, np.zeros(ex.shape[1])]; x.np = st.np + ex.shape[1]; return x
def acc(st): t, th = st.b.t.values, st.b.th.values; return ext(st, np.column_stack([t ** 2 * np.sin(th), t ** 2 * np.cos(th)]))
def one(a):
    s, r, b, n = a
    try:
        st = ustar(s, b, r, floor=FL, clip=7.); _, S, c0 = st.pg(); i = S[0].argmax(); P0 = 365.25 / F[i]; res = st.fit()[2]; mod = st.y0 - res; t, th = st.b.t.values, st.b.th.values; d = t * 365.25; o = np.argsort(d); g = np.zeros(len(t), int); g[o] = np.r_[0, np.cumsum(np.diff(d[o]) > 1.)]; nv = g.max() + 1; rng = np.random.default_rng(int(s) % 2 ** 32)
        Z = np.concatenate([st.pg(np.array([mod + res * rng.choice([-1, 1], nv)[g] for _ in range(50)]))[1].max(1) for _ in range(n // 50)]); be = Z.std() * np.sqrt(6) / np.pi; mu = Z.mean() - .5772 * be; x = S[0, i]; q = st.orbit(P0); xa = acc(st); Sa = xa.pg()[1][0]; ja = Sa.argmax(); xs = ext(st, np.column_stack([f(k * th) for k in (2, 3, 4) for f in (np.cos, np.sin)])); Ss = xs.pg()[1][0]; M = r.M; f = lambda z: np.sqrt((z ** 2).mean())
        ca = xa.fit()[3]; D = {}
        for v in (0, 1):
            k = st.b.fov.values == v
            if k.sum() > 14: y = Star.__new__(Star); y.__dict__.update(st.__dict__); y.b = st.b[k].reset_index(drop=True); y.X, y.y0, y.e0, y.n = st.X[k], st.y0[k], st.e0[k], int(k.sum()); w = y.pg()[1][0]; D[f'S_f{v}'] = w[max(i - 3, 0):i + 4].max()
        return dict(sid=s, name=r.sheet, G=r.G, grp=r.grp, plx=r.plx, mk=r.mk, M=M, n=st.n, nv=nv, se=np.median(st.e0), rms0=f(res), rms1=f(q['r']), c0=c0[0], chi1=q['chi'], S=x, mu=mu, beta=be, zmax=Z.max(), lfv=float(np.log10(max(-np.expm1(-np.exp(-(x - mu) / be)), 1e-99))), P0=P0, P=q['P'], e=q['e'], a=q['a'], inc=q['inc'], plxf=q['plx'], m=mass(q['a'], q['plx'], q['P'], M) / MJS, S_acc=Sa[ja], P_acc=365.25 / F[ja], Sacc_same=Sa[i], cacc=ca, S_sa=Ss[i], Z0=Z[:20].tolist(), ruwe=r.ruwe, mpk=r.ipd_frac_multi_peak, ha=r.ipd_gof_harmonic_amplitude, **D)
    except Exception as ex: return dict(sid=s, err=repr(ex)[:90])
def inj(a):
    s, r, b, nk = a; rng = np.random.default_rng(int(s) % 2 ** 31 + 3); o = []; b = b.reset_index(drop=True); M = r.M
    for _ in range(nk):
        P = np.exp(rng.uniform(np.log(50), np.log(6000))); m = np.exp(rng.uniform(np.log(.2), np.log(40))); e = min(rng.beta(.87, 3.03), .85); inc = np.arccos(rng.uniform(-1, 1)); mm = m * MJS; aa = mm / (M + mm) * ((M + mm) * (P / 365.25) ** 2) ** (1 / 3) * r.plx; q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        try:
            st = ustar(s, q, r, floor=FL, clip=7.); S = st.pg()[1][0]; i = S.argmax(); x = (s, r.G, r.plx, M, st.n, P, m, e, aa, S[i], np.nan, np.nan, np.nan, np.nan, np.nan)
            if S[i] > 14: f = st.orbit(365.25 / F[i]); x = x[:10] + (f['P'], mass(f['a'], f['plx'], f['P'], M) / MJS, f['e'], acc(st).pg()[1][0].max(), np.sqrt((f['r'] ** 2).mean()) / np.median(st.e0))
            o.append(x)
        except Exception: pass
    return o
if __name__ == '__main__':
    md, n = sys.argv[1], int(sys.argv[2]); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); g = cat(); J = [(s, g.loc[s], b, n) for s, b in t.groupby('sid') if s in g.index and len(b) >= 22]; np.random.default_rng(1).shuffle(J)
    if md == 'inject': b_ = pd.read_parquet(O + SMP + '_b.parquet'); ok = set(b_[(b_.lfv > -2)].sid); J = [j for j in J if j[0] in ok]
    if len(sys.argv) > 3: I = set(map(int, sys.argv[3:])); J = [j for j in J if j[0] in I]
    print(md, 'stars', len(J), flush=True); R = []
    with Pool(int(os.environ.get('NP', 5))) as p:
        for i, x in enumerate(p.imap_unordered(one if md == 'search' else inj, J, chunksize=2)):
            R += [x] if md == 'search' else x
            if i % 200 == 199: print(i, flush=True)
    if md == 'search': R = pd.DataFrame(R); print('errors', R.err.notna().sum() if 'err' in R else 0)
    else: R = pd.DataFrame(R, columns='sid G plx M n P m e a S Pf mf ef Sacc rr'.split())
    if len(sys.argv) > 3: print(R.drop(columns='Z0', errors='ignore').T.to_string())
    else: R.to_parquet(O + (SMP + ('_b.parquet' if md == 'search' else '_inj.parquet'))); print(len(R))
