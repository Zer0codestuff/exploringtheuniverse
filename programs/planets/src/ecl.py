"""Single-eclipse timing for detached binaries. mid(d, P, t0, w): fits every eclipse near t0 + nP (half width w days) with an iterated smooth template (free time, depth factor, slope)."""
import sys; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd, etv; from scipy.interpolate import LSQUnivariateSpline; from scipy.optimize import least_squares
def mid(d, P, t0, w, nk=24, it=6, minfrac=.6):
    d = d.sort_values('t'); t, f, ex = d.t.values, d.f.values, d.exp.values; n = np.round((t - t0) / P).astype(int); x = t - t0 - n * P; k = abs(x) < w; G = []
    for (s, m), i in d[k].assign(n=n[k]).groupby(['sec', 'n']).indices.items():
        j = np.where(k)[0][i]; X = x[j]; cad = np.median(np.diff(np.sort(t[j]))) if len(j) > 5 else 1
        if len(j) > 8 and len(j) * cad > minfrac * 2 * w and X.min() < -.45 * w and X.max() > .45 * w and np.diff(np.sort(X)).max() < .12 * w + cad: G.append(dict(s=s, n=m, x=X, f=f[j], ex=ex[j][0], src=d.src.values[j][0], dt=0., A=1.))
    if len(G) < 3: return None, None
    for g in G: o = abs(g['x']) > .75 * w; g['f'] = g['f'] / (np.polyval(np.polyfit(g['x'][o], g['f'][o], 1), g['x']) if o.sum() > 3 else np.median(g['f']))
    sh = [g for g in G if g['ex'] < 700]; T = sh if len(sh) > 4 else G
    for _ in range(it):
        X = np.concatenate([g['x'] - g['dt'] for g in T]); Y = np.concatenate([(g['f'] - 1) / g['A'] for g in T]); o = np.argsort(X); X, Y = X[o], Y[o]; kn = np.linspace(-w, w, nk + 2)[1:-1]; q = np.ones(len(X), bool)
        for _ in range(3): sp = LSQUnivariateSpline(X[q], Y[q], kn[(kn > X[q].min() + .01 * w) & (kn < X[q].max() - .01 * w)], k=3); r = Y - sp(X); q = abs(r) < 5 * 1.48 * np.median(abs(r)); X, Y = X + np.arange(len(X)) * 1e-12, Y
        for g in G:
            ss = np.linspace(-.5, .5, 7) * g['ex'] / 86400 if g['ex'] > 700 else [0.]
            fn = lambda p: (1 + p[1] * np.mean([sp(np.clip(g['x'] - p[0] + z, -w, w)) for z in ss], 0)) * (1 + p[2] + p[3] * g['x'] / w) - g['f']
            r = least_squares(fn, [g['dt'], g['A'], 0, 0], x_scale=[.001, .1, .001, .001], loss='soft_l1', f_scale=3 * np.std(g['f'][abs(g['x']) > .75 * w]) + 1e-5); C = np.linalg.pinv(r.jac.T @ r.jac) * (r.fun ** 2).sum() / max(len(r.fun) - 4, 1); g['dt'], g['A'] = r.x[:2]; g['e'], g['eA'], g['rms'] = np.sqrt(C[0, 0]), np.sqrt(C[1, 1]), np.std(r.fun)
        c = np.median([g['dt'] for g in T]); [g.update(dt=g['dt'] - c) for g in G]
    # absolute zero point: symmetry axis of the final template (the loop above recentres it, which loses the time of the eclipse type as a whole)
    y = np.linspace(-.6 * w, .6 * w, 400); c = np.linspace(-.35 * w, .35 * w, 701); u = np.linspace(0, .6 * w, 200); m = [((sp(v + u) - sp(v - u)) ** 2).mean() - .02 * (np.mean(sp(v + u[:40]) + sp(v - u[:40]))) ** 2 for v in c]; z0 = c[int(np.argmin(m))]; [g.update(dt=g['dt'] + z0) for g in G]
    return pd.DataFrame([dict(sec=g['s'], n=g['n'], t=t0 + g['n'] * P, oc=g['dt'] * 86400, e=g['e'] * 86400, A=g['A'], eA=g['eA'], ex=g['ex'], src=g['src'], rms=g['rms']) for g in G]), sp
