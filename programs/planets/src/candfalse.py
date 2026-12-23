"""False and wrong orbits in the final list. Three nulls per star, all with the star's own scan pattern and noise, all through the same search and cuts (S > 22, S_acc > 15, period within 25% of Gaia's):
flip: sign of all residuals of a visit flipped at random; roll: residuals moved to other visits (cyclic shift, keeps slow noise, breaks the scan phase). The residuals still contain the planet, which makes both nulls too hard, so these are upper limits;
clean flip and clean roll: the same after the orbit is taken out. wrong: orbit put back on clean rolled noise, how often does the search return another period (more than 25% off)?
-> out/candfalse.csv    usage: SMP=cand NP=2 candfalse.py nnull nwrong"""
import sys; sys.path.insert(0, 'programs/planets/src'); from ucdblind import *; n0, n1 = int(sys.argv[1]), int(sys.argv[2]); W = pd.read_parquet(O + 'candfinal.parquet'); W = W[(W.verdict == 'single') & (W.orbit_ok == 'yes') & (W.mp < 13)]
def go(a):
    s, r, b = a
    try:
        st = ustar(s, b, r, floor=FL, clip=7.); PG = W.period[s]; res = st.fit()[2]; mod = st.y0 - res; P0 = 365.25 / F[st.pg()[1][0].argmax()]; q = st.orbit(P0); r1 = np.asarray(q['r'])[:st.n]; full = st.y0 - r1; d = st.b.t.values * 365.25; o = np.argsort(d); n = len(d); g = np.zeros(n, int); g[o] = np.r_[0, np.cumsum(np.diff(d[o]) > 1.)]; rng = np.random.default_rng(int(s) % 2 ** 32); io = np.empty(n, int); io[o] = np.arange(n)
        flip = lambda x: x * rng.choice([-1, 1], g.max() + 1)[g]; roll = lambda x: x[o][(io + rng.integers(4, n - 4)) % n] * rng.choice([-1, 1]); out = dict(source_id=s, S=W.S[s])
        xa = acc(st)
        def count(Y):
            S = st.pg(Y)[1]; j = S.argmax(1); m = S.max(1); near = abs(np.log(365.25 / F[j] / PG)) < .25; k = (m > 22) & near; na = 0
            for i in np.where(k)[0]: na += xa.pg(Y[i])[1][0].max() > 15
            return (m > 22).sum(), na, np.quantile(m, .99)
        for lab, f, x in (('flip', flip, res), ('roll', roll, res), ('cflip', flip, r1), ('croll', roll, r1)):
            c = [count(np.array([(mod if lab in ('flip', 'roll') else st.y0 - res) + f(x) for _ in range(50)])) for _ in range(n0 // 50)]; out[lab + '_S'], out[lab], out[lab + '_q99'] = sum(z[0] for z in c), sum(z[1] for z in c), max(z[2] for z in c)
        Y = np.array([full + roll(r1) for _ in range(n1)]); S = st.pg(Y)[1]; j = S.argmax(1); ok = S.max(1) > 22; P = np.array([st.orbit(365.25 / F[a_], y=y_)['P'] if k_ else np.nan for a_, y_, k_ in zip(j, Y, ok)]); out.update(nw=int(ok.sum()), wrong=int((ok & (abs(np.log(P / PG)) > .25)).sum()), P=P0, Pfit=q['P']); return out
    except Exception as ex: return dict(source_id=s, err=repr(ex)[:90])
if __name__ == '__main__':
    t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); c = cat(); J = [(s, c.loc[s], b) for s, b in t[t.sid.isin(W.index)].groupby('sid')]; print(len(J), flush=True); R = []
    with Pool(int(os.environ.get('NP', 2))) as p:
        for i, x in enumerate(p.imap_unordered(go, J, chunksize=2)):
            R.append(x)
            if i % 100 == 99: print(i + 1, flush=True)
    R = pd.DataFrame(R); R.to_csv(O + 'candfalse.csv', index=False); print('errors', R.err.notna().sum() if 'err' in R else 0)
    for k in ('flip', 'roll', 'cflip', 'croll'): print(k, 'realisations', len(R) * n0, 'S > 22:', int(R[k + '_S'].sum()), 'pass all cuts:', int(R[k].sum()), 'expected false orbits among', len(R), ': %.2f' % (R[k].sum() / n0))
    print('wrong period: %.2f%% of %d, expected number %.1f' % (100 * R.wrong.sum() / R.nw.sum(), R.nw.sum(), (R.wrong / R.nw).sum())); print('stars with more than 20% wrong', (R.wrong / R.nw > .2).sum()); print('FALSE DONE')
