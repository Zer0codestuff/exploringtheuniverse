"""Astrometric posterior of one EB orbit: P, e, phase from a wide box, linear part analytic; isotropic prior on orientation, flat in log a. usage: astpost.py sid Pmin Pmax [n] -> out/astpost_<sid>.parquet
tp = periastron time in BTJD (BJD - 2457000)"""
import os, sys; os.environ['SMP'] = 'eb'; sys.path.insert(0, 'programs/planets/src'); from ebblind import *
def post(s, P0, P1, n=200000, inner=True, seed=1):
    g = cat(); b = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); b = b[b.sid == s]; r = g.loc[s]; st = (estar if inner else ustar)(s, b, r, floor=FL, clip=7.); rng = np.random.default_rng(seed); X, y, e, m = st.aug(); W = 1 / e; Q, _ = np.linalg.qr(X * W[:, None]); yq = y * W; yq = yq - Q @ (Q.T @ yq); c0 = (yq ** 2).sum(); nu = st.n - st.np - 7; M = np.r_[np.ones(st.n), np.zeros(m)]
    bb = pd.concat([st.b, st.b.iloc[:m]], ignore_index=True); q0 = st.orbit(np.sqrt(P0 * P1)); s2 = max(1., q0['chi'] / nu); out = []
    for _ in range(n):
        P, ec, ph = np.exp(rng.uniform(np.log(P0), np.log(P1))), rng.uniform(0, .92), rng.uniform(); K = kcols(bb, P, ec, ph) * (M * W)[:, None]; K = K - Q @ (Q.T @ K); G = K.T @ K; h = K.T @ yq
        try: L = np.linalg.cholesky(G + 1e-9 * np.trace(G) * np.eye(4))
        except np.linalg.LinAlgError: continue
        t = np.linalg.solve(L.T, np.linalg.solve(L, h)); c = c0 - h @ t; lw = -c / 2 / s2 - np.log(np.diag(L)).sum(); T = t + np.linalg.solve(L.T, rng.normal(size=4)) * np.sqrt(s2); a, inc, om, Om = campbell(*T); lw += -4 * np.log(a) - np.log(max(np.sin(np.radians(inc)), 1e-3) ** 2)
        out.append((lw, P, ec, ph, a, inc, om, Om, c))
    o = pd.DataFrame(out, columns='lw P e ph a inc om Om chi'.split()); w = np.exp(o.lw - o.lw.max()); o['w'] = w / w.sum(); return st, r, o, q0
if __name__ == '__main__':
    s, P0, P1 = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]); st, r, o, q0 = post(s, P0, P1, int(sys.argv[4]) if len(sys.argv) > 4 else 200000)
    print({k: np.round(v, 3) for k, v in q0.items() if k not in ('r', 'p')}, 'n', st.n, 'ess', 1 / (o.w ** 2).sum()); d = o.sample(4000, weights=o.w, replace=True, random_state=1); d['m'] = [mass(a, r.plx, P, r.M) / MJS for a, P in zip(d.a, d.P)]; import inspect; K = inspect.getsource(kcols); print(K[:700]); d.to_parquet(O + f'astpost_{s}.parquet')
    for k in ('P', 'e', 'a', 'inc', 'om', 'Om', 'ph', 'm'): print(k, np.percentile(d[k], [2.5, 16, 50, 84, 97.5]).round(3))
