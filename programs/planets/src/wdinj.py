"""Injections of planets at 0.5 to 6 au around white dwarfs (0.6 Msun, two progenitor-independent priors: log-uniform mass and separation). wdinj.py n_per_star tr.parquet b.parquet [tr b ...] -> out/wd_inj.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src'); from occ import *
def two(a):
    s, r, b, nk = a; rng = np.random.default_rng(int(s) % 2 ** 31 + 11); o = []; b = b.reset_index(drop=True); M = .6
    for _ in range(nk):
        sep = np.exp(rng.uniform(np.log(.5), np.log(6))); m = np.exp(rng.uniform(np.log(.2), np.log(13))); e = min(rng.beta(.87, 3.03), .85); inc = np.arccos(rng.uniform(-1, 1)); mu = m * 9.546e-4; P = 365.25 * np.sqrt(sep ** 3 / (M + mu)); aa = mu / (M + mu) * sep * r.plx
        q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        try:
            st = star(s, q, r); _, S, c0 = st.pg(); i = S[0].argmax(); x = (s, r.G, r.plx, P, sep, m, e, aa, S[0, i], np.nan, np.nan, np.nan)
            if S[0, i] > 15: f = st.orbit(365.25 / F[i]); x = x[:9] + (f['P'], mass(f['a'], f['plx'], f['P'], M) / ME / MJE, sacc(st, i))
            o.append(x)
        except Exception: pass
    return o
if __name__ == '__main__':
    nk = int(sys.argv[1]); cat = pd.read_parquet(O + 'cat.parquet'); G = []
    for f, g in zip(sys.argv[2::2], sys.argv[3::2]):
        b = pd.read_parquet(g).drop_duplicates('sid'); ok = b[(b.lfap > -2) & (b.rms1 < 2.2 * b.se) & (b.n >= 22)].sid; d = pd.read_parquet(f); d = d[d.sid.isin(ok)].drop_duplicates(['sid', 'tid']); G += [(s, cat.loc[s], x, nk) for s, x in d.groupby('sid')]
    R = []; print('stars', len(G), flush=True)
    with Pool(int(os.environ.get('NP', 3))) as p:
        for i, l in enumerate(p.imap_unordered(two, G, chunksize=4)):
            R += l
            if i % 200 == 0 or i == len(G) - 1: pd.DataFrame(R, columns='sid G plx P sep m e a S Pf mf Sacc'.split()).to_parquet(O + 'wd_inj.parquet'); print(i, len(R), flush=True)
