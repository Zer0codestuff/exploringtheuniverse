"""Coordinator check of TIC 140659978: eclipse times measured with a different method (generalised-Gaussian eclipse + parabola,
no template, no shared code), period scan of primary and secondary separately, and an independent Gaia orbit scan with raw epochs."""
import sys, numpy as np, pandas as pd; from scipy.optimize import least_squares, curve_fit
sys.path.insert(0, '.')
S = 4653000064764423040; d = pd.read_parquet(f'data/planets/eb/lc/{S}.parquet'); print(d.groupby('src').sec.nunique().to_dict(), 'sectors', d.sec.nunique())
P = 9.440098; t, f = d.t.values, d.f.values
# find phases of the two eclipses from the data
b = np.arange(0, P, .02); T0 = d.t.min(); x = (t - T0) % P; m = np.array([np.median(f[(x >= u) & (x < u + .02)]) if ((x >= u) & (x < u + .02)).sum() > 5 else 1 for u in b])
p1 = b[m.argmin()] + .01; far = abs((b - p1 + P / 2) % P - P / 2) > 1; p2 = b[far][m[far].argmin()] + .01; print('eclipse phases [d]', p1, p2, 'depths', 1 - m.min(), 1 - m[far].min())
def ecl(x, c, A, w, g): return A * np.exp(-(abs(x - c) / abs(w)) ** g)
def run(p0):
    k = np.round((t - T0 - p0) / P); u = t - T0 - p0 - k * P; q = abs(u) < .35; o = np.argsort(u[q]); X, Y = u[q][o], f[q][o]
    r = least_squares(lambda v: (v[4] - ecl(X, *v[:4]) - Y) / .003, [0, .2, .08, 2.5, 1], loss='soft_l1'); c0, A0, w0, g0, _ = r.x; print('   mean shape: depth %.3f width %.3f power %.2f' % (A0, w0, g0)); R = []
    for (s, n), i in d[q].groupby([d.sec[q], k[q]]).groups.items():
        g = d.loc[i]; z = g.t.values - T0 - p0 - n * P; y = g.f.values; dt = np.median(np.diff(np.sort(z)))
        if (abs(z - c0) < .08).sum() * dt < .12 or z.min() > c0 - .12 or z.max() < c0 + .12: continue
        ex = g.exp.iloc[0] / 86400; sub = np.linspace(-.5, .5, 5) * ex if ex > .005 else [0]
        fn = lambda v: (v[2] + v[3] * z + v[4] * z ** 2) * (1 - np.mean([ecl(z + a, v[0], v[1], w0, g0) for a in sub], 0)) - y
        h = least_squares(fn, [c0, A0, 1, 0, 0], loss='soft_l1', f_scale=.002, x_scale=[.001, .01, .001, .01, .1]); C = np.linalg.pinv(h.jac.T @ h.jac) * (h.fun ** 2).sum() / max(len(z) - 5, 1)
        R.append((s, n, T0 + p0 + n * P + h.x[0], np.sqrt(C[0, 0]) * 86400, h.x[1]))
    R = pd.DataFrame(R, columns=['sec', 'n', 't', 'e', 'A']); return R[(R.e < 120) & (abs(R.A / R.A.median() - 1) < .2)]
def scan(R, tag, extra=30):
    e = np.hypot(R.e, extra); B = np.column_stack([np.ones(len(R)), R.n]); y = R.t.values * 86400; y = y - np.median(y - P * 86400 * R.n) - P * 86400 * R.n
    def c2(p): A = B if p is None else np.column_stack([B, np.cos(2 * np.pi * R.t / p), np.sin(2 * np.pi * R.t / p)]); q, *_ = np.linalg.lstsq(A / e.values[:, None], y / e, rcond=None); return (((y - A @ q) / e) ** 2).sum(), y - A @ q
    G = np.geomspace(50, 4000, 800); c = np.array([c2(p)[0] for p in G]); z = c2(None); rng = np.random.default_rng(0); N = []
    o = np.argsort(R.t.values); blk = np.zeros(len(R), int); blk[o] = np.r_[0, np.cumsum(np.diff(R.t.values[o]) > 60)]     # sign flips of whole observing blocks separated by > 60 d
    print('%s: %d eclipses, median error %.0f s, chi2 linear %.0f, best period %.0f d chi2 %.0f, amplitude rms %.0f s, blocks %d' % (tag, len(R), R.e.median(), z[0], G[c.argmin()], c.min(), z[1].std(), blk.max() + 1)); return z[1], G[c.argmin()]
p, s = run(p1), run(p2); rp, Pp = scan(p, 'primary'); rs, Ps = scan(s, 'secondary', 45)
# do the two eclipses move together (third body) or apart (apsidal motion), or independently (spots)?
a = pd.DataFrame(dict(t=p.t.values, r=np.asarray(rp))); c = pd.DataFrame(dict(t=s.t.values, r=np.asarray(rs))); bins = np.arange(1300, 4400, 40)
u = a.groupby(np.digitize(a.t, bins)).r.mean(); v = c.groupby(np.digitize(c.t, bins)).r.mean(); j = u.index.intersection(v.index); r0 = np.corrcoef(u[j], v[j])[0, 1]
rng = np.random.default_rng(1); z = np.array([np.corrcoef(u[j], np.roll(v[j], k))[0, 1] for k in range(1, len(j))]); print('primary against secondary shifts in 40 d bins: r = %.2f over %d bins; circular shifts reach it %d of %d; slope %.2f' % (r0, len(j), (z >= r0).sum(), len(z), np.polyfit(u[j], v[j], 1)[0]))
q = pd.read_csv('nodes/circumbinary-companion-tic-140659978/data/eclipse_times.csv')
for nm, R in (('primary', p), ('secondary', s)):
    k = q[q.eclipse == nm]; i = np.array([abs(k.t_btjd - x).values.argmin() for x in R.t]); D = (R.t.values - k.t_btjd.values[i]) * 86400; g = abs(D - np.median(D)) < 300; print(nm, 'my times minus the agent times: n %d median %.0f s, scatter %.0f s' % (g.sum(), np.median(D[g]), 1.48 * np.median(abs(D[g] - np.median(D[g])))))
from gdr4 import epochs, fit
E = epochs.load(S); print('Gaia epochs', len(E), list(E.columns)[:12])

# does the published three-body orbit predict the shifts of each eclipse type? slope 1 = yes, 0 = no
sys.path.insert(0, 'nodes/circumbinary-companion-tic-140659978'); from threebody import model
J = pd.read_csv('nodes/circumbinary-companion-tic-140659978/data/posterior_joint.csv'); print(list(J.columns)); 
r = E.copy(); a = fit.linear(r); print('linear', a if not isinstance(a, dict) else {k: a[k] for k in list(a)[:6]}); o = fit.orbit_scan(r, pmin=.15, pmax=8., nper=3000); print('orbit', {k: v for k, v in o.items() if np.ndim(v) == 0} if isinstance(o, dict) else o)
import pickle; pickle.dump((p, s), open('data/planets/coord_tic.pkl', 'wb'))
