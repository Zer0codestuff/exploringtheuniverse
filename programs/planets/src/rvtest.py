"""Independent RV test of an astrometric orbit. Astrometry-only posterior -> predicted RV curves (both node choices, amplitude fixed by the physics).
T = max over posterior samples of [RV chi2 gain - astrometric chi2 loss]. Null: permute nightly velocities. No RV information enters the astrometric fit."""
import sys; sys.path.insert(0, 'programs/planets/src'); from joint import *
def astro_post(st, M, P0, nstep=2500, seed=0, emax=.8):
    v0 = pd.DataFrame(dict(t=[-1., 0., 1.], rv=[0., 0., 0.], e=[1., 1., 1.], ins=['x'] * 3)); J = Joint(st, v0, M, jv=1e7)
    X, y, e, m = st.aug(); nu = st.n - st.np - 7
    r = J.fit(P0, 30, seed); sc = max(1., 2 * r.cost / nu); J.eA = J.eA * np.sqrt(sc); J.reweigh()        # scale errors to reduced chi2 = 1
    c, S = J.mcmc(J.fit(P0, 12, 1).x, nstep, 32, seed); c = c[(c[:, 1] ** 2 + c[:, 2] ** 2) < emax ** 1]; return J, c
def curves(J, c, t):
    keep = J.v; J.v = pd.DataFrame(dict(t=t, rv=0., e=1., ins='x')); V = np.array([J.model(q, True)[1] for q in c]); K = np.array([J.model(q, True)[2] for q in c]); J.v = keep; return V, K
def rvtest(st, v, M, P0, nperm=5000, nsamp=1500, seed=0, verbose=True, slope=False, nshift=400):
    J, c = astro_post(st, M, P0); rng = np.random.default_rng(seed); c = c[rng.choice(len(c), min(nsamp, len(c)), replace=False)]; ch = np.array([J.chi(q) for q in c]); pen = ch - ch.min()
    V, K = curves(J, c, v.t.values); V = np.vstack([V, -V]); pen = np.r_[pen, pen]; Kp = np.percentile(K, [16, 50, 84]); P_ = np.percentile(np.exp(c[:, 0]), [16, 50, 84]); mm = np.percentile(np.exp(c[:, 6]), [16, 50, 84])
    I = pd.get_dummies(v.ins).values.astype(float); I = np.column_stack([I, v.t.values]) if slope else I; e = v.e.values; jit = {i: np.sqrt(max(g.rv.var() - (g.e ** 2).mean(), .25)) for i, g in v.groupby('ins')}; et = np.hypot(e, v.ins.map(jit).values.astype(float)); Q, _ = np.linalg.qr(I / et[:, None])
    pr = lambda A: A - (A @ Q) @ Q.T
    Vw = pr(V / et); n2 = (Vw ** 2).sum(1); r0 = pr(v.rv.values / et)
    def T(r): return (2 * Vw @ r - n2 - pen)
    t0 = T(r0); k = t0.argmax(); idx = np.arange(len(v)); g = v.ins.values; Tn = np.empty(nperm)
    for j in range(nperm):
        p = idx.copy()
        for i in np.unique(g): p[g == i] = rng.permutation(idx[g == i])
        Tn[j] = T(pr(v.rv.values[p] / et[p])).max()          # each velocity travels with its own error
    # second null: slide the whole velocity series by a random orbital phase (keeps clustering, gaps, errors)
    Pm = np.median(np.exp(c[:, 0])) / 365.25; Ts = []
    cs = c[rng.choice(len(c), min(300, len(c)), replace=False)]; chs = np.array([J.chi(q) for q in cs]) - ch.min()
    def Tshift(d):
        V_, _k = curves(J, cs, v.t.values + d); V_ = np.vstack([V_, -V_]); W = pr(V_ / et); return (2 * W @ r0 - (W ** 2).sum(1) - np.r_[chs, chs]).max()
    T00 = Tshift(0.); Ts = np.array([Tshift(d) for d in rng.uniform(.0, 1., nshift) * Pm]); ps = (1 + (Ts >= T00).sum()) / (nshift + 1)
    if verbose: print('phase-slide null: T %.1f, p = %.3g of %d shifts; T of nulls 50/95/99%% %s' % (T00, ps, nshift, np.percentile(Ts, [50, 95, 99]).round(1)))
    pv = (1 + (Tn >= t0.max()).sum()) / (nperm + 1); free = (Vw @ r0) / n2                       # best-fitting scale of the predicted curve, 1 = as predicted
    o = dict(P=P_, K=Kp, m=mm, T=t0.max(), p=pv, pshift=ps, scale=free[k], escale=1 / np.sqrt(n2[k]), rvchi0=(r0 ** 2).sum(), nrv=len(v), jit=jit)
    if verbose: print('astrometry only: P', P_.round(0), 'K_pred', Kp.round(2), 'm', mm.round(0), '| RV gain T %.1f of chi2 %.1f, p = %.2g, amplitude relative to prediction %.2f +- %.2f, N %d' % (o['T'], o['rvchi0'], pv, o['scale'], o['escale'], len(v)))
    return o, J, c
if __name__ == '__main__':
    tr = pd.read_parquet(O + 'tr25f.parquet'); cat = pd.read_parquet(O + 'cat.parquet')
    s, f, P0 = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]); v = clean_rv(rv_carm(f)); st = star(s, tr[tr.sid == s], cat.loc[s], hg=hgof(s)); rvtest(st, v, cat.loc[s].mass, P0)
