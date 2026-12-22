"""All significant 25 pc signals: Kepler posterior from epochs + Hipparcos-Gaia + public RVs -> out/batch.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src'); from jointall import *
def work(a):
    s, P1 = a
    try:
        tr = pd.read_parquet(O + 'tr25f.parquet', filters=[('sid', '==', s)]); c = pd.read_parquet(O + 'cat.parquet').loc[s]; M = c.mass if np.isfinite(c.mass) else .7; h = hgof(s); st = star(s, tr, c, hg=h); v = rvset.get(rvset.load(), s, 8); nrv = 0 if v is None else len(v)
        if h is None and nrv == 0: return None
        if not nrv: v = pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x'))
        J = Joint(st, v, M, jv=1e7 if not nrv else 3.); best = None
        for P0 in sorted({round(P1), 1200, 2200, 4000, 8000}):
            if nrv: J.jv = {i: 3. for i in J.jv}; J.reweigh(); r = J.solve(P0, 8); ll = 2 * r.cost + np.log(v.e.values ** 2 + v.ins.map(J.jv).values ** 2).sum()
            else: r = J.fit(P0, 10); ll = 2 * r.cost
            if best is None or ll < best[0]: best = (ll, r, dict(J.jv))
        ll, r, J.jv = best; J.reweigh(); ra, rr = J.parts(r.x); nu = st.n - st.np - 7; c2 = ((ra / J.eA[:len(ra)]) ** 2).sum(); sc = max(1., np.sqrt(c2 / nu)); J.eA = J.eA * sc; J.reweigh(); n0 = J.null(); f = J.chi(r.x)
        ch, S = J.mcmc(r.x, 1500, 28); ch = ch[np.random.default_rng(0).permutation(len(ch))[:1500]]; X = [J.model(q, True) for q in ch]; q = summary(ch, 0, M); q['K'] = np.percentile([x[2] for x in X], [16, 50, 84]); q['a'] = np.percentile([1e3 * x[3] for x in X], [16, 50, 84])
        o = dict(sid=s, M=M, nrv=nrv, hg=h is not None, P1=P1, scale=sc, dchi=n0 - f, rms=1e3 * ra.std(), rms_rv=rr.std() if nrv else np.nan, tau=S.get_autocorr_time(quiet=True).max(), Pbest=np.exp(r.x[0]), mbest=np.exp(r.x[6]))
        for k, x in q.items(): o[k + '_lo'], o[k], o[k + '_hi'] = x
        return o
    except Exception as e: return dict(sid=s, err=repr(e)[:200])
if __name__ == '__main__':
    b = pd.read_parquet(O + 'b25k.parquet'); q = b[(b.lfap < -2.5) & (b.rms1 < 2 * b.se) & (b.hgchi.notna() | (b.nrv >= 8))].sort_values('lfap'); print(len(q), flush=True); R = []
    with Pool(5) as p:
        for o in p.imap_unordered(work, [(int(s), P) for s, P in zip(q.sid, q.P0)]):
            if o: R.append(o); print(len(R), o.get('sid'), o.get('err', ''), flush=True); pd.DataFrame(R).to_parquet(O + 'batch.parquet')
