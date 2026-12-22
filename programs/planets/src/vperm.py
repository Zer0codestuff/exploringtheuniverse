"""Visit-level null for every star: residuals of the single star model, sign flipped per visit (transits within 2 days share one sign). Keeps error sizes, visit pattern and within-visit correlation.
Per-star Gumbel fit -> log10 FAP over 20 to 6000 d. usage: NP=3 vperm.py nflip [sid ...] -> out/vperm.parquet (all stars) or prints (listed stars)"""
import sys; sys.path.insert(0, 'programs/planets/src'); from blind import *
def one(a):
    s, r, b, n = a
    try:
        st = star(s, b, r); _, S, _ = st.pg(); res = st.fit()[2]; mod = st.y0 - res; t = st.b.t.values * 365.25; o = np.argsort(t); g = np.zeros(len(t), int); g[o] = np.r_[0, np.cumsum(np.diff(t[o]) > 1.)]; nv = g.max() + 1; rng = np.random.default_rng(int(s) % 2 ** 32)
        Z = np.concatenate([st.pg(np.array([mod + res * rng.choice([-1, 1], nv)[g] for _ in range(50)]))[1].max(1) for _ in range(max(n // 50, 1))]); be = Z.std() * np.sqrt(6) / np.pi; mu = Z.mean() - .5772 * be; x = S[0].max()
        return dict(sid=s, n=st.n, nv=nv, S=x, mu=mu, beta=be, zmax=Z.max(), k=int((Z >= x).sum()), nflip=len(Z), lfv=float(np.log10(max(-np.expm1(-np.exp(-(x - mu) / be)), 1e-99))), Z0=Z[:20].tolist())
    except Exception as ex: return dict(sid=s, err=repr(ex)[:80])
if __name__ == '__main__':
    n = int(sys.argv[1]); ids = [int(x) for x in sys.argv[2:]]; cat = pd.read_parquet(O + 'cat.parquet'); d = pd.concat([pd.read_parquet(O + f) for f in ('tr25f.parquet', 'tr25m.parquet', 'trwd.parquet', 'trrv.parquet')]).drop_duplicates(['sid', 'tid'])
    if ids: d = d[d.sid.isin(ids)]
    J = ((s, cat.loc[s], b, n) for s, b in d.groupby('sid') if s in cat.index and len(b) >= 22 and cat.loc[s].C == cat.loc[s].C)
    with Pool(int(os.environ.get('NP', 3))) as P: R = pd.DataFrame(P.imap_unordered(one, J, chunksize=4))
    if ids: print(R.drop(columns='Z0').to_string())
    else: R.to_parquet(O + 'vperm.parquet'); print(len(R), R.lfv.isna().sum())
