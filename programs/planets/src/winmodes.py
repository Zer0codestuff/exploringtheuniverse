"""Three versions of the window test for one star; the version is chosen by the error reached on reference stars with and without an injected equal star. usage: winmodes.py group sid [Gwidth] [colour width]"""
import sys; GRP, SID = sys.argv[1], int(sys.argv[2]); DG, DC = (float(x) for x in (sys.argv[3:5] or (.7, .5))); sys.argv = ['x', 'fit', GRP]; sys.path.insert(0, 'programs/planets/src'); import runpy; W_ = runpy.run_path('programs/planets/src/winlight.py', run_name='w'); globals().update({k: v for k, v in W_.items() if not k.startswith('__')})
rw = L[L.source_id == SID].iloc[0]; o = track(SID, rw.P, rw.M); rng = np.random.default_rng(0); c_ = 'bprp' if 'bprp' in g else 'grp'; RR = [s for s in RF if s in g.index and abs(g.G[s] - g.G[SID]) < DG and abs(g[c_][s] - g[c_][SID]) < DC]; q0 = np.array([np.average(V[s].q, weights=V[s].w) for s in RR]); cm = np.median(q0); cs = 1.48 * np.median(abs(q0 - cm)); print('references', len(RR), 'mean width %.0f +- %.0f, target %.0f' % (cm, cs, np.average(V[SID].q, weights=V[SID].w)))
def fit(v, mode, o=o):
    E, N_ = pos(o, v.t.values); D2 = ((E * np.sin(v.th) + N_ * np.cos(v.th)).values) ** 2; X = np.column_stack([D2, np.ones(len(v))] + ([np.sin(2 * v.th), np.cos(2 * v.th), (v.fov == 1).astype(float)] if mode == 0 else [])); y = v.q.values; k = np.ones(len(y), bool); w = np.sqrt(v.w.values)
    for _ in range(4):
        A = X[k] * w[k, None]; b_ = y[k] * w[k]
        if mode == 2: A = np.vstack([A, [0, 1 / cs]]); b_ = np.r_[b_, cm / cs]
        b = np.linalg.lstsq(A, b_, rcond=None)[0]; r = y - X @ b; k = abs(r) < 5 * max(1.4826 * np.median(abs(r[k])), 10)
    return b[0]
def injv(s, f): i = IX[s]; E, N_ = pos(o, Z['t'][i]); return visits(i, (f, E * np.sin(Z['th'][i]) + N_ * np.cos(Z['th'][i])))
I3 = {s: injv(s, .45) for s in RR[:25]}; v = V[SID]; vis = np.r_[0, np.cumsum(np.diff(v.t.values) * 365.25 > 1.)]; u = np.unique(vis); h = lambda x: (np.quantile(x, .84) - np.quantile(x, .16)) / 2
print('orbit P %.0f e %.2f separation %.1f mas, visits %d' % (o['P'], o['e'], o['sep'], len(u)))
for m, n in enumerate(('free constant, sin2, cos2, field', 'free constant only', 'constant tied to references')):
    z = np.array([fit(V[s], m) for s in RR]); y = np.array([fit(x, m) for x in I3.values()]); bs = [fit(v.iloc[np.concatenate([np.where(vis == q)[0] for q in rng.choice(u, len(u))])], m) for _ in range(400)]; t = fit(v, m); er = np.hypot(np.std(bs), h(z)); print('%-33s references %.3f +- %.3f | pair 55:45 injected %.3f +- %.3f | TARGET %.3f, bootstrap %.3f | distance to pair %.1f sigma, to single %.1f' % (n, np.median(z), h(z), np.median(y), h(y), t, np.std(bs), (np.median(y) - t) / er, (t - np.median(z)) / er))
