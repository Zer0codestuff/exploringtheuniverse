"""Injection-recovery over the whole 25 pc M-dwarf sample for the occurrence of cold giants. usage: NP=3 occ.py [k per star] -> out/occ_inj.parquet
Injected: P log-uniform 50 to 10000 d, m log-uniform 0.1 to 13 M_J (0.03 to 13 with SMALL=1), e ~ Beta(0.87, 3.03), isotropic. Same pipeline and same cuts as the real search."""
import sys; sys.path.insert(0, 'programs/planets/src'); from blind import *; from inject import orb
MJE = 317.83
def host(b):
    """M dwarfs whose residuals after the best orbit are clean: usable for planet search"""
    k = (b.C > 1.7) & (b.M < .66) & (b.M > .075) & (b.plx > 40) & (b.G < 16) & (b.n >= 22); return b[k], b[k & (b.rms1 < 2.2 * b.se)]
def sacc(st, i):
    t, th = st.b.t.values, st.b.th.values; ex = np.column_stack([t ** 2 * np.sin(th), t ** 2 * np.cos(th)]); x2 = Star.__new__(Star); x2.__dict__.update(st.__dict__); x2.X = np.column_stack([st.X, ex]); x2.prior = np.r_[st.prior, np.zeros(2)]; x2.np = st.np + 2; return x2.pg()[1][0].max()
def one(a):
    s, r, b, nk = a; rng = np.random.default_rng(int(s) % 2 ** 31 + 7); o = []; b = b.reset_index(drop=True)
    for _ in range(nk):
        P = np.exp(rng.uniform(np.log(50), np.log(2e4))); m = np.exp(rng.uniform(np.log(.1), np.log(13))); e = min(rng.beta(.87, 3.03), .85); inc = np.arccos(rng.uniform(-1, 1)); mu = m * 9.546e-4; aa = mu / (r.mass + mu) * ((r.mass + mu) * (P / 365.25) ** 2) ** (1 / 3) * r.plx
        q = b.copy(); q['w'] = b.w + orb(b, P, e, aa, inc, *rng.uniform(0, 2 * np.pi, 2), rng.uniform())
        try:
            st = star(s, q, r); _, S, c0 = st.pg(); i = S[0].argmax(); x = (s, r.G, r.C, r.plx, r.mass, st.n, P, m, e, aa, S[0, i], np.nan, np.nan, np.nan, np.nan, np.nan)
            if S[0, i] > 15: f = st.orbit(365.25 / F[i]); x = x[:11] + (f['P'], mass(f['a'], f['plx'], f['P'], r.mass) / ME / MJE, 1e3 * np.sqrt((f['r'] ** 2).mean()), f['e'], sacc(st, i))
            o.append(x)
        except Exception: pass
    return o
if __name__ == '__main__':
    nk = int(sys.argv[1]) if len(sys.argv) > 1 else 2; cat = pd.read_parquet(O + 'cat.parquet'); b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid'); al, us = host(b); q = us[us.lfap > -2]; print('M dwarfs', len(al), 'usable', len(us), 'quiet', len(q), flush=True)
    d = pd.concat([pd.read_parquet(O + f) for f in ('tr25f.parquet', 'tr25m.parquet')]); d = d[d.sid.isin(q.sid)].drop_duplicates(['sid', 'tid']); G = [(s, cat.loc[s], x, nk) for s, x in d.groupby('sid') if s in cat.index and cat.loc[s].mass == cat.loc[s].mass]; del d; np.random.default_rng(3).shuffle(G); R = []
    with Pool(int(os.environ.get('NP', 3))) as p:
        for i, l in enumerate(p.imap_unordered(one, G, chunksize=4)):
            R += l
            if i % 400 == 0 or i == len(G) - 1: pd.DataFrame(R, columns='sid G C plx M n P m e a S Pf mf rms ef Sacc'.split()).to_parquet(O + 'occ_inj2.parquet'); print(i, len(R), flush=True)
