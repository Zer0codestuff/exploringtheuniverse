"""B2: what is left in the epochs of one star after the outer orbit: circular second signal, period scan 1.5 to 700 d, outer orbit refitted linearly (partials) at every period; false alarm by shuffling visits; noise per visit and within visits. usage: bdres.py <id>"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; from bdfit import *
s = int(sys.argv[1]); b = build.one(s).query("t > -2.6").sort_values("t").reset_index(drop=True); r = K_.loc[s]; f = fit(b, (r.period, r.eccentricity, r.t_periastron / r.period), .1); k = abs(f['res']) < 1.2; print('dropped', (~k).sum()); b = b[k].reset_index(drop=True); f = fit(b, (r.period, r.eccentricity, r.t_periastron / r.period), .1); g = np.r_[0, np.cumsum(np.diff(b.t.values) * 365.25 > 1)]; q = pd.DataFrame(dict(t=b.t, deg=np.degrees(b.th) % 180, fov=b.fov, row=b.row, res=f['res'], s=b.s, chi=b.chi, g=g)); vm = q.groupby('g').res.transform('mean'); n = q.groupby('g').res.transform('size'); print('scatter of visit means %.3f, inside visits %.3f' % (q.groupby('g').res.mean().std(), (q.res - vm)[n > 1].std()))
p = [np.log(f['P']), f['e'], f['ph']]; X0 = model(b, f['P'], f['e'], f['ph']); q0 = np.linalg.lstsq(X0 / b.s.values[:, None], b.w.values / b.s.values, rcond=None)[0]; D = []
for i, h in enumerate((1e-4, 1e-4, 1e-4)): a = list(p); a[i] += h; D.append((model(b, np.exp(a[0]), a[1], a[2]) @ q0 - X0 @ q0) / h)
vv = b.fov.values * 1.; X = np.column_stack([X0] + D + [vv * b.t, vv * b.t ** 2]); w = 1 / np.hypot(b.s.values, .02); Q, _ = np.linalg.qr(X * w[:, None]); pr = lambda z: z - Q @ (Q.T @ z); t = b.t.values * 365.25; sn, cs = np.sin(b.th.values), np.cos(b.th.values); F = np.arange(1 / 700, 1 / 1.5, .1 / np.ptp(t) / 2); res = pr(b.w.values * w)
def scan(Y):
    S = np.zeros((len(F), Y.shape[1]))
    for i, f_ in enumerate(F): c, d = np.cos(2 * np.pi * f_ * t), np.sin(2 * np.pi * f_ * t); B, _ = np.linalg.qr(pr(np.column_stack([c * cs, c * sn, d * cs, d * sn]) * w[:, None])); S[i] = ((B.T @ Y) ** 2).sum(0)
    return S
S = scan(res[:, None])[:, 0] / res.var() / 2; rng = np.random.default_rng(0); nv = g.max() + 1; Z = np.column_stack([pr(res * rng.choice([-1, 1], nv)[g]) for _ in range(200)]); M = (scan(Z) / Z.var(0) / 2).max(0); o = np.argsort(-S); u = []
for i in o:
    if all(abs(F[i] - F[j]) > 1 / np.ptp(t) for j in u): u.append(i)
    if len(u) == 8: break
res_ = res / w; print('rms after telescope drift %.3f mas, chi2/dof %.2f' % (res_.std(), (res ** 2).sum() / (len(res) - X.shape[1]))); print('best periods', [(round(1 / F[i], 2), round(S[i], 1)) for i in u], 'null max: median %.1f 95%% %.1f 99%% %.1f' % tuple(np.quantile(M, [.5, .95, .99])), 'p', (M >= S.max()).mean())
