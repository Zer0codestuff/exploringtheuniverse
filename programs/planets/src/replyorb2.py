"""Calibration of the share: (a) phase shifted orbits of the same stars, true share about 0; (b) model free distribution of lambda (NPMLE on a grid), share above 0.6"""
import sys; sys.argv = ['x']; src = open('programs/planets/src/replyorb.py').read(); exec(src.split('# 1. recompute')[0]); exec('# 2. shares' + src.split('# 2. shares')[1].split("O_ = t[t.cls")[0])
O_ = t[t.cls == 'Orbital']; lg = O_[O_.period.between(1500, 2000) & (O_.sig < 40)]; rng = np.random.default_rng(8)
def shifted(u, k): u = u.copy(); x = N[np.sort(u.j.values)].astype(float); u = u.sort_values('j'); u['A'] = x[:, k, 0]; u['B'] = x[:, k, 1]; return u[u.A > 0]
LG = np.arange(0, 3.01, .05)
def npm(u, nb=30):
    def fit(L):
        h = np.ones(len(LG)) / len(LG)
        for _ in range(400): h = (L * h / (L @ h)[:, None]).mean(0)
        return h
    x = LG[None] * u.B.values[:, None]; z = np.logaddexp(x, -x) - np.log(2) - .5 * LG[None] ** 2 * u.A.values[:, None]; L = np.exp(z - z.max(1, keepdims=True)); f = lambda h: np.array([h[LG < .3].sum(), h[(LG >= .3) & (LG < .6)].sum(), h[(LG >= .6) & (LG < 1.5)].sum(), h[LG >= 1.5].sum()]); b = np.array([f(fit(L[rng.integers(0, len(L), len(L))])) for _ in range(nb)]); return f(fit(L)), np.quantile(b, [.025, .975], axis=0)
J = I[I.Pf.between(1500, 2000) & I.mf.between(5, 150) & (I.sg < 40)]; R_ = J[abs(np.log(J.Pf / J.P)) < .2]; W_ = J[abs(np.log(J.Pf / J.P)) >= .2]
for n, q in (('right', R_), ('pieces', W_)): print('injected', n, len(q), 'share with lambda <.3, .3 to .6, .6 to 1.5, >1.5:', [round(float(m.mean()), 2) for m in (q.al < .3, q.al.between(.3, .6), q.al.between(.6, 1.5), q.al > 1.5)])
for lo, hi in ((.5, 10), (.5, 2), (2, 4), (4, 10)):
    u = use(lg); u = u[u.es.between(lo, hi)]; print(f'== S/N {lo} to {hi}')
    shares('real', u, I, (1500, 2000), True)
    for k in (1, 2): shares('phase shifted %d' % k, shifted(u, k), I, (1500, 2000), True)
    a, b = npm(u); print('   real, free shape: <.3, .3-.6, .6-1.5, >1.5:', a.round(2), b.round(2).tolist()); a, b = npm(shifted(u, 1), 5); print('   shifted, free shape:', a.round(2), flush=True)
