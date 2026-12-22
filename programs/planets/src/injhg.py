"""Injection test of the epochs + Hipparcos-Gaia fit on real quiet stars. injhg.py planet|long|small N
planet: P 1500..4500 d, a 250..500 uas. long: P 15..150 yr companions with the same 5.5 yr curvature. small: P 1000..2500, a 70..130 uas"""
import sys; sys.path.insert(0, 'programs/planets/src'); from jointall import *
from scipy.optimize import least_squares as LS
def go(a):
    s, mode, seed = a; rng = np.random.default_rng(seed)
    try:
        tr = pd.read_parquet(O + 'tr25f.parquet', filters=[('sid', '==', s)]); c = pd.read_parquet(O + 'cat.parquet').loc[s]; M = c.mass if np.isfinite(c.mass) else .7; h = hgof(s); st = star(s, tr, c, hg=h); v0 = pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x')); J = Joint(st, v0, M, jv=1e7)
        P = np.exp(rng.uniform(*np.log(dict(planet=(1500, 4500), long=(15 * 365, 150 * 365), small=(1000, 2500))[mode]))); e = rng.uniform(0, .3) if mode != 'long' else rng.beta(1, 1.5) * .9; w = rng.uniform(0, 2 * np.pi); ci = rng.uniform(-1, 1)
        amp = rng.uniform(.25, .5) if mode == 'planet' else rng.uniform(.07, .13); q = np.array([np.log(P), np.sqrt(e) * np.sin(w), np.sqrt(e) * np.cos(w), rng.uniform(0, 2 * np.pi), ci, rng.uniform(0, 2 * np.pi), 0.])
        if mode == 'long':                                                 # scale mass so the non-linear part has 0.10..0.16 mas rms, like GJ 10840
            t = rng.uniform(.10, .16); f = lambda lm: np.std(st.fit(y=J.model(np.r_[q[:6], lm], True)[0][:st.n])[2]) if False else np.std((lambda y: y - st.X[:, :5] @ np.linalg.lstsq(st.X[:, :5], y, rcond=None)[0])(J.model(np.r_[q[:6], lm], True)[0][:st.n]))
            g = np.linspace(np.log(3), np.log(3e5), 80); k = np.array([f(x) for x in g]); i = np.argmax(k > t); q[6] = g[i] if k.max() > t else np.nan
            if not np.isfinite(q[6]): return None
        else: q[6] = 0.; a1 = J.model(q, True)[3]; q[6] = np.log(amp / a1)
        A = J.model(q); st.y0 = st.y0 + A[:st.n]
        if h is not None: st.hg = (h[0] + A[J.nA - 2], h[1] + A[J.nA - 1]) + tuple(h[2:])
        J = Joint(st, v0, M, jv=1e7); R = [J.fit(P0, 10, seed=k) for k, P0 in enumerate((1200, 2200, 4000, 9000))]; r = min(R, key=lambda x: x.cost); sc = max(1., np.sqrt(2 * r.cost / (st.n - st.np - 7))); J.eA = J.eA * sc; J.reweigh(); ch, S = J.mcmc(r.x, 1200, 28)
        Pq, mq = np.percentile(np.exp(ch[:, 0]), [2.5, 16, 50, 84, 97.5]), np.percentile(np.exp(ch[:, 6]), [2.5, 16, 50, 84, 97.5]); return dict(sid=s, mode=mode, G=c.G, P=P, e=e, inc=np.degrees(np.arccos(ci)), m=np.exp(q[6]), n=st.n, scale=sc, **{f'P{i}': x for i, x in enumerate(Pq)}, **{f'm{i}': x for i, x in enumerate(mq)})
    except Exception as ex: return dict(sid=s, mode=mode, err=repr(ex)[:100])
if __name__ == '__main__':
    mode, N = sys.argv[1], int(sys.argv[2]); b = pd.read_parquet(O + 'b25k.parquet'); lo, hi = (8.5, 11.2)
    q = b[(b.hgchi < 6) & (b.S < 11) & (b.rms1 < 1.35 * b.se) & b.G.between(lo, hi) & (b.n > 60) & (b.C > 1.2)]; print('quiet hosts', len(q), flush=True); rng = np.random.default_rng(5); s = rng.choice(q.sid.values, N, replace=N > len(q))
    with Pool(5) as p: R = pd.DataFrame([x for x in p.imap_unordered(go, [(int(x), mode, i) for i, x in enumerate(s)]) if x])
    R.to_parquet(O + f'injhg_{mode}.parquet'); g = R[R.P2.notna()]; print(len(g), 'median P_fit/P %.3f, m_fit/m %.3f' % ((g.P2 / g.P).median(), (g.m2 / g.m).median()), 'truth in 68%%: P %.2f m %.2f; in 95%%: P %.2f m %.2f' % (((g.P > g.P1) & (g.P < g.P3)).mean(), ((g.m > g.m1) & (g.m < g.m3)).mean(), ((g.P > g.P0) & (g.P < g.P4)).mean(), ((g.m > g.m0) & (g.m < g.m4)).mean()))
    if mode == 'long': print('companions with P > 15 yr whose 97.5%% upper limit is below 4000 d: %d of %d' % ((g.P4 < 4000).sum(), len(g)))
