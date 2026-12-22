"""Three versions of the window test for J2314+6939, chosen by the error they reach on 20 reference dwarfs with and without an injected 23% second star, not by the target."""
import sys; SID = 2215027510585500672; sys.argv = ['x', 'fit', 'ucd']; sys.path.insert(0, 'programs/planets/src'); import runpy; W_ = runpy.run_path('programs/planets/src/winlight.py', run_name='w'); globals().update({k: v for k, v in W_.items() if not k.startswith('__')})
rw = L[L.source_id == SID].iloc[0]; o = track(SID, rw.P, rw.M); rng = np.random.default_rng(0)
RR = [s for s in RF if g.phot_g_mean_mag.get(s, 0) > 19.2] if 'phot_g_mean_mag' in g else RF; print('faint references', len(RR), 'G', g.G.reindex(RR).quantile([0, .5, 1]).round(1).tolist(), 'target G', round(g.G[SID], 2))
q0 = {s: np.average(V[s].q, weights=V[s].w) for s in RR}; col = g.grp.reindex(RR); print('mean q of references: median %.0f, scatter %.0f; slope with G-RP %.0f' % (np.median(list(q0.values())), 1.48 * np.median(abs(np.array(list(q0.values())) - np.median(list(q0.values())))), np.polyfit(col.fillna(col.median()), list(q0.values()), 1)[0]), ' target G-RP', round(g.grp[SID], 2), 'references', col.quantile([.05, .5, .95]).round(2).tolist())
cm = np.median(list(q0.values())); cs = 1.48 * np.median(abs(np.array(list(q0.values())) - cm))
def fit(v, mode):
    E, N_ = pos(o, v.t.values); D2 = ((E * np.sin(v.th) + N_ * np.cos(v.th)).values) ** 2; one = np.ones(len(v)); X = np.column_stack([D2, one] + ([np.sin(2 * v.th), np.cos(2 * v.th), (v.fov == 1).astype(float)] if mode == 0 else [])); y = v.q.values; k = np.ones(len(y), bool); s = 1.4826 * np.median(abs(y - np.median(y)))
    for _ in range(4):
        w = 1 / np.sqrt(1 / v.w.values + 0 * s); A = X[k] * w[k, None]; b_ = y[k] * w[k]
        if mode == 2: A = np.vstack([A, [0, 1 / cs]]); b_ = np.r_[b_, cm / cs]
        b = np.linalg.lstsq(A, b_, rcond=None)[0]; r = y - X @ b; s = 1.4826 * np.median(abs(r[k])); k = abs(r) < 5 * max(s, 10)
    return b[0]
def injv(s, f): i = IX[s]; E, N_ = pos(o, Z['t'][i]); return visits(i, (f, E * np.sin(Z['th'][i]) + N_ * np.cos(Z['th'][i])))
I3 = {f: {s: injv(s, f) for s in RR[:25]} for f in (.23, .5)}
v = V[SID]; vis = np.r_[0, np.cumsum(np.diff(v.t.values) * 365.25 > 1.)]; u = np.unique(vis)
for m, n in enumerate(('free constant, sin2, cos2, field', 'free constant only', 'constant tied to the references')):
    z = np.array([fit(V[s], m) for s in RR]); h = lambda x: (np.quantile(x, .84) - np.quantile(x, .16)) / 2; bs = [fit(v.iloc[np.concatenate([np.where(vis == q)[0] for q in rng.choice(u, len(u))])], m) for _ in range(600)]
    y = {f: np.array([fit(x, m) for x in d.values()]) for f, d in I3.items()}; print(n, '| references %.3f +- %.3f' % (np.median(z), h(z)), *['| injected %.2f: %.3f +- %.3f' % (f, np.median(a), h(a)) for f, a in y.items()], '| TARGET %.3f, bootstrap error %.3f, 97.5%% %.3f 99.5%% %.3f' % (fit(v, m), np.std(bs), *np.quantile(bs, [.975, .995])))
