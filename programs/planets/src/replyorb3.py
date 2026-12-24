import sys; sys.argv = ['x']; exec(open('programs/planets/src/replyorb2.py').read().split('for lo, hi in')[0].split("J = I[I.Pf")[0])
tab = pd.read_csv('nodes/which-gaia-small-orbits-are-real/data/orbits.csv.gz', index_col=0); P_ = t[t.cls == 'Poorly']
def cum(u, nb=60):
    def fit(L):
        h = np.ones(len(LG)) / len(LG)
        for _ in range(300): h = (L * h / (L @ h)[:, None]).mean(0)
        return h
    x = LG[None] * u.B.values[:, None]; z = np.logaddexp(x, -x) - np.log(2) - .5 * LG[None] ** 2 * u.A.values[:, None]; L = np.exp(z - z.max(1, keepdims=True)); f = lambda h: np.array([h[LG >= c - 1e-6].sum() for c in (.5, .6, .7)]); b = np.array([f(fit(L[rng.integers(0, len(L), len(L))])) for _ in range(nb)]); return f(fit(L)).round(2), np.quantile(b, [.025, .975], axis=0).round(2).tolist()
long_ = lambda k: k[k.period.between(1500, 2000) & (k.sig < 40)]
for lab, k in (('Orbital long', long_(O_)), ('Poorly long', long_(P_)), ('Orbital 400-1500 sig<10', O_[O_.period.between(400, 1500) & (O_.sig < 10)]), ('Orbital <100 sig<10', O_[(O_.period < 100) & (O_.sig < 10)]), ('Orbital 500-1000 sig 10-40', O_[O_.period.between(500, 1000) & O_.sig.between(10, 40)]), ('OA strict long', long_(t[t.cls == 'OA strict']))):
    k = use(k); 
    for lo, hi in ((.5, 10), (2, 10)): v = k[k.es.between(lo, hi)]; v = v if len(v) < 3000 else v.sample(3000, random_state=1); print('%-28s S/N %g to %g n %4d | share with lambda above .5, .6, .7:' % (lab, lo, hi, len(v)), *cum(v), '| table mean p %.3f' % tab.p_moves_as_predicted.reindex(v.index).mean(), flush=True)
