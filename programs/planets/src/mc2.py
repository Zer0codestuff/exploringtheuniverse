"""Joint MCMC for any star of rvset: mc2.py sid P0[,P0] nstep [inner periods ...] -> out/post_<sid>.npz"""
import sys; sys.path.insert(0, 'programs/planets/src'); from jointall import *
def setup(s, inner=(), trf='tr25f.parquet', slope=False, vv=None):
    tr = pd.read_parquet(O + trf, filters=[('sid', '==', s)]); c = pd.read_parquet(O + 'cat.parquet').loc[s]; v = rvset.get(rvset.load(), s) if vv is None else vv; st = star(s, tr, c, hg=hgof(s))
    E = np.column_stack([f(2 * np.pi * v.t.values * 365.25 / P) for P in inner for f in (np.cos, np.sin)]) if len(inner) else None; return st, v, c, Joint(st, v, c.mass, jv=3., slope=slope, extra=E)
def post(s, P0s, nstep, inner=(), nw=32, slope=False, **k):
    st, v, c, J = setup(s, inner, slope=slope, **k); R = []
    for P0 in P0s: J.jv = {i: 3. for i in J.jv}; J.reweigh(); r = J.solve(P0, 16); ll = 2 * r.cost + np.log(v.e.values ** 2 + v.ins.map(J.jv).values ** 2).sum(); R.append((ll, r, dict(J.jv)))
    ll, r, jv = min(R, key=lambda x: x[0]); J.jv = jv; J.reweigh(); ra, rr = J.parts(r.x); sc = max(1., np.sqrt(((ra / J.eA[:len(ra)]) ** 2).sum() / (st.n - st.np - 7))); J.eA = J.eA * sc; J.reweigh(); q = r.x
    print(s, 'best P %.0f, astro scale %.2f, rms %.1f uas, %.2f m/s, jit %s' % (np.exp(q[0]), sc, 1e3 * ra.std(), rr.std(), {a.split(':')[0]: round(float(b), 1) for a, b in jv.items()}))
    ch, S = J.mcmc(q, nstep, nw); ch = ch[np.random.default_rng(0).permutation(len(ch))[:4000]]; X = [J.model(x, True) for x in ch]; K = np.array([x[2] for x in X]); a = 1e3 * np.array([x[3] for x in X]); P = np.exp(ch[:, 0]); o = summary(ch, 0, c.mass); o['K'] = np.percentile(K, [16, 50, 84]); o['a_uas'] = np.percentile(a, [16, 50, 84]); o['a_AU'] = np.percentile((c.mass * (P / 365.25) ** 2) ** (1 / 3), [16, 50, 84])
    print('  accept %.2f tau max %.0f of %d' % (S.acceptance_fraction.mean(), S.get_autocorr_time(quiet=True).max(), nstep)); [print('  %-6s %.4g +%.2g -%.2g' % (k_, x[1], x[2] - x[1], x[1] - x[0])) for k_, x in o.items()]; print('  m 2.5-97.5%% %.0f %.0f ME' % tuple(np.percentile(np.exp(ch[:, 6]), [2.5, 97.5]))); np.savez(O + f'post_{s}.npz', c=ch, K=K, a=a); return J, r, ch
if __name__ == '__main__': post(int(sys.argv[1]), [float(x) for x in sys.argv[2].split(',')], int(sys.argv[3]), [float(x) for x in sys.argv[4:]])
