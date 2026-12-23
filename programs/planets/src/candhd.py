"""HD 132406 (known planet, called a pair by the images) and other bright stars: second light split by TDI gate, telescope, half of the mission and with single visits left out, against 60 reference stars treated the same way. usage: candhd.py fit"""
import sys; sys.path[:0] = ['programs/planets/src']; import candwin as cw; from candwin import *; E = pd.read_parquet(O + 'candfinal.parquet')
def vis(d, sel): return visits({k: v[sel] for k, v in d.items()})
def hist(d): return np.bincount(d['g'], minlength=len(GA)) / len(d['g'])
def bright(h): z = np.array([abs(hist(d) - h).sum() for d in ALL]); r = [ALL[i] for i in np.argsort(z)[:60]]; print('  gate mix of the star', dict(zip(GA, h.round(2))), 'references differ by', np.sort(z)[[0, 30, 59]].round(2)); [moments(d) for d in r if 'done' not in d]; [d.__setitem__('done', np.ones(len(d['t']))) for d in r]; return r      # references with the same mix of gates (the main run takes the same flux per window, which may be an ungated fainter star)
ALL = cw.RD; print('references', len(ALL), flush=True)
def split(s):
    d = load(s); r = cw.L.loc[s]; o = orbit(r); moments(d); cw.RD = bright(hist(d)); print('\n', s, 'G %.2f' % r.phot_g_mean_mag, 'sep %.1f' % o['sep'], 'flux', np.median(d['A']).round(), 'ref flux', np.round(np.quantile([np.median(x['A']) for x in cw.RD], [0, .5, 1])))
    cuts = {'all': lambda d: d['g'] >= 0, 'telescope 1': lambda d: d['fov'] == 1, 'telescope 2': lambda d: d['fov'] == 2, 'first half': lambda d: d['t'] < 0, 'second half': lambda d: d['t'] >= 0}
    for g in np.unique(d['g']): cuts[f'gate {GA[g]}'] = lambda d, g=g: d['g'] == g
    for lab, f in cuts.items():
        k = f(d)
        if k.sum() < 60: continue
        a = slope(vis(d, k), o); z = np.array([slope(vis(x, f(x)), o)[0] for x in cw.RD if f(x).sum() > 60]); z = z[np.isfinite(z)]; m, sc = (np.median(z), (np.quantile(z, .84) - np.quantile(z, .16)) / 2) if len(z) > 8 else (0, np.nan); print('  %-12s windows %4d  second light %+.3f  ref %+.3f +- %.3f (%d)  formal %.3f   %.1f sigma' % (lab, k.sum(), a[0] - m, m, sc, len(z), a[1], (a[0] - m) / np.hypot(1.3 * a[1], sc)))
    v = visits(d); g = np.r_[0, np.cumsum(np.diff(v.t.values) * 365.25 > 2)]; J = [slope(v[g != j], o)[0] for j in range(g.max() + 1)]; full = slope(v, o)[0]; J = np.array(J); print('  leaving one visit out: %.3f to %.3f (all %.3f); jackknife error %.3f, visits %d' % (J.min(), J.max(), full, np.sqrt((len(J) - 1) / len(J) * ((J - J.mean()) ** 2).sum()), len(J)))
    b = np.quantile(proj(o, v.t.values, v.th.values) ** 2, [0, .25, .5, .75, 1]); D2 = proj(o, v.t.values, v.th.values) ** 2; print('  excess width by D^2 quartile', [(round(b[i]), round(float(np.average(v.q[(D2 >= b[i]) & (D2 <= b[i + 1])], weights=v.w[(D2 >= b[i]) & (D2 <= b[i + 1])])))) for i in range(4)])
for s in (1594127865540229888, 4717981481137833984, 5012648845035812608, 1571163362603640960, 2242956033645960960): split(s)
B = E[(E.phot_g_mean_mag < 9.5) & (E.sep <= 85)]; B = B.assign(z=B.x / B.s, mix=B.gated); print('\nbright stars: share beyond 2 sigma', (B.z > 2).mean().round(4), 'below -2', (B.z < -2).mean().round(4), len(B)); K = E[E.known_system.notna() & (E.sep <= 85)]; print('known systems', len(K), 'mean x/xT weighted', np.average(K.x / K.xT, weights=1 / ((K.s / K.xT) ** 2 + .15 ** 2)).round(3))
