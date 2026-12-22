"""Astrometry-only posterior (epochs + HG if available) for a list of stars: epost.py sid [sid ...] -> out/epost.jsonl
Answers: is it a planet whatever the period? Compares single star, constant acceleration, jerk, Kepler orbit."""
import sys, json; sys.argv, A = sys.argv[:1], sys.argv[1:]; sys.path.insert(0, 'programs/planets/src'); from final import *
from multiprocessing import Pool
CATK = pd.read_parquet(O + 'names.parquet') if os.path.exists(O + 'names.parquet') else None
def one(s):
    try:
        L = [pd.read_parquet(O + f, filters=[('sid', '==', s)]) for f in ('tr25f.parquet', 'tr25m.parquet', 'trwd.parquet', 'trrv.parquet')]; tr = next(x for x in L if len(x)); r = CAT.loc[s]; M = r.mass if r.mass == r.mass else .6
        st = star(s, tr, r, hg=hgof(s)); v = pd.DataFrame(dict(t=[-1., 0., 1.], rv=0., e=1., ins='x')); J = Joint(st, v, M, jv=1e7); t, th = st.b.t.values, st.b.th.values; X, y, e, m = st.aug()
        def pol(ks): Z = np.vstack([np.column_stack([t ** k * f(th) for k in ks for f in (np.sin, np.cos)]), np.zeros((m, 2 * len(ks)))]); return solve(np.column_stack([X, Z]), y, e)[3]
        c0 = J.null(); acc, jerk = pol([2]), pol([2, 3]); R = [J.fit(P0, 10, seed=i) for i, P0 in enumerate((900., 1500., 2300., 3500., 6000.))]; b = min(R, key=lambda x: x.cost); sc = max(1., np.sqrt(2 * b.cost / (st.n - st.np - 7))); J.eA = J.eA * sc; J.reweigh(); ch, S = J.mcmc(b.x, 5000, 36, seed=1); tau = S.get_autocorr_time(quiet=True).max()
        ch = ch[np.random.default_rng(0).permutation(len(ch))[:6000]]; pc = lambda x: [float(z) for z in np.percentile(x, [2.5, 16, 50, 84, 97.5]).round(3)]; mj = np.exp(ch[:, 6]) / 317.83
        o = dict(sid=int(s), M=float(M), n=int(st.n), hg=st.hg is not None, c0=round(c0, 1), acc=round(acc, 1), jerk=round(jerk, 1), orb=round(2 * b.cost, 1), Pbest=float(np.exp(b.x[0])), sc=round(sc, 2), tau=round(float(tau)), P=pc(np.exp(ch[:, 0])), e=pc(ch[:, 1] ** 2 + ch[:, 2] ** 2), m_MJ=pc(mj), planet=float((mj < 13).mean()))
        # single-telescope and half checks at the best orbit
        for f in (0, 1): k = (st.b.fov == sorted(st.b.fov.unique())[f]).values; x2 = Star.__new__(Star); x2.__dict__.update(st.__dict__); x2.b = st.b[k].reset_index(drop=True); x2.y0, x2.X, x2.e0 = st.y0[k], st.X[k], st.e0[k]; x2.n = int(k.sum()); J2 = Joint(x2, v, M, jv=1e7); o[f'fov{f}'] = [round(J2.null(), 1), round(J2.chi(b.x), 1), x2.n]
    except Exception as ex: o = dict(sid=int(s), err=repr(ex)[:200])
    open(O + 'epost.jsonl', 'a').write(json.dumps(o) + '\n'); print(json.dumps(o), flush=True)
if __name__ == '__main__':
    with Pool(2) as p: p.map(one, [int(a) for a in A], chunksize=1)
