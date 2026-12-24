"""Goal I: own blind orbit fits from raw epochs. usage: rdfit.py real <list.csv> <out.parquet> | inj <list.csv> <real.parquet> <out.parquet> [ntrial]
real: blind scan in period, eccentricity, phase, then full fit; errors from the covariance scaled to the residuals; the same without the epochs before 2014-11-29, and how these epochs fit the orbit made without them.
inj: own orbit removed, residuals sign-flipped by whole visits, new orbit with the same A, period and distance and e = 0, 0.3, 0.6, 0.9 put on the same epochs; same blind fit."""
import sys, os; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd, build; from multiprocessing import Pool; from bdfit import fit, model
def basis(b, P, e, ph):                                            # arrays of nonlinear parameters -> design tensor (k, n, 10)
    t = b.t.values; M = np.mod(2 * np.pi * (t[None] * 365.25 / P[:, None] - ph[:, None]) + np.pi, 2 * np.pi) - np.pi; e = e[:, None]; E = M + e * np.sin(M) / (1 - e * np.cos(M)).clip(.3)
    for _ in range(25): E -= np.clip((E - e * np.sin(E) - M) / (1 - e * np.cos(E)), -.5, .5)
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); s, c = np.sin(b.th.values), np.cos(b.th.values); L = np.stack([s, c, t * s, t * c, b.fw.values, (b.fov.values == 1) * 1.], -1); return np.concatenate([np.broadcast_to(L, (len(P),) + L.shape), np.stack([x * c, x * s, y * c, y * s], -1)], -1)
PG, EG, FG = np.meshgrid(np.geomspace(50, 6000, 110), [.02, .35, .65, .88], np.arange(0, 1, .1), indexing='ij'); PG, EG, FG = PG.ravel(), EG.ravel(), FG.ravel()
def blind(b, j, ntop=4):
    w = 1 / np.hypot(b.s.values, j); y = b.w.values * w; C = np.empty(len(PG))
    for i in range(0, len(PG), 800):
        X = basis(b, PG[i:i + 800], EG[i:i + 800], FG[i:i + 800]) * w[None, :, None]; N = np.einsum('kni,knj->kij', X, X) + 1e-9 * np.eye(10); r = np.einsum('kni,n->ki', X, y); C[i:i + 800] = y @ y - np.einsum('ki,ki->k', r, np.linalg.solve(N, r[..., None])[..., 0])
    o = np.argsort(C); top = [];
    for i in o:
        if all(abs(np.log(PG[i] / PG[q])) > .12 for q in top): top.append(i)
        if len(top) == ntop: break
    cost = lambda f: np.minimum((f['res'] * w) ** 2, 25).sum(); F = []
    for i in top:
        for e0, ph in {(EG[i], FG[i]), (.5, FG[i])}:
            try: F.append(fit(b, (PG[i], e0, ph), j))
            except Exception: pass
    return min(F, key=cost)
def errs(b, f, j):                                                 # covariance of P, e, ph, linear part -> errors of P, e, a, plx, A
    w = 1 / np.hypot(b.s.values, j); p = np.array([f['P'], f['e'], f['ph']]); X = model(b, *p); q = np.linalg.lstsq(X * w[:, None], b.w.values * w, rcond=None)[0]; h = [f['P'] * 1e-4, 1e-4, 1e-4]; J = [((model(b, *(p + np.eye(3)[k] * h[k])) - model(b, *(p - np.eye(3)[k] * h[k]))) @ q / 2 / h[k]) for k in range(3)]; Y = np.column_stack(J + [X]) * w[:, None]; r = (b.w.values - X @ q) * w; s2 = max((r ** 2).sum() / max(len(r) - 13, 1), 1e-9); C = np.linalg.pinv(Y.T @ Y) * s2
    def g(v): A, B, F, G = v[8:12]; u = (A * A + B * B + F * F + G * G) / 2; z = A * G - B * F; a = np.sqrt(u + np.sqrt(max(u * u - z * z, 0))); return np.array([v[0], v[1], a, v[7], a / v[7] / (v[0] / 365.25) ** (2 / 3)])
    v0 = np.r_[p, q]; D = np.array([(g(v0 + d) - g(v0 - d)) / 2 / np.abs(d).max() for d in np.diag(np.maximum(abs(v0) * 1e-5, 1e-6))]).T; return g(v0), np.sqrt(np.diag(D @ C @ D.T))
def full(b, j0=.1, start=None):
    f = blind(b, j0) if start is None else fit(b, start, j0); m = 1.4826 * np.median(abs(f['res'])); k = abs(f['res']) < 6 * max(m, .05); b = b[k].reset_index(drop=True); j = max(np.sqrt(max(m ** 2 - np.median(b.s) ** 2, 0)), .02); f = fit(b, (f['P'], f['e'], f['ph']), j); v, s = errs(b, f, j); return f, b, j, v, s
def pack(v, s, x=''): return {x + n: a for n, a in zip(('P', 'e', 'a', 'plx', 'A', 'sP', 'se', 'sa', 'splx', 'sA'), np.r_[v, s])}
def real(s):
    try:
        b = build.one(int(s)).sort_values('t').reset_index(drop=True); f, b, j, v, e = full(b); g = np.r_[0, np.cumsum(np.diff(b.t.values) * 365.25 > 1)]; o = dict(source_id=s, n=len(b), nv=g.max() + 1, rms=f['res'].std(), jit=j, ph=f['ph'], inc=f['inc'], TA=f['ti'][0], TB=f['ti'][1], TF=f['ti'][2], TG=f['ti'][3], chi=np.sqrt(np.mean((f['res'] / np.hypot(b.s, j)) ** 2)), **pack(v, e)); early = b.t.values < -2.6; o['nearly'] = early.sum(); tp = (f['ph'] + np.arange(-40, 41)) * f['P'] / 365.25; o['nperi'] = sum(((abs(((b.t.values - 0) * 365.25 / f['P'] - f['ph'] + .5) % 1 - .5) < .05)).astype(int)); o['tp0'] = tp[np.argmin(abs(tp))]
        if early.sum():
            c = b[~early].reset_index(drop=True); f2 = fit(c, (f['P'], f['e'], f['ph']), j); q = np.linalg.lstsq(model(c, f2['P'], f2['e'], f2['ph']) / np.hypot(c.s, j).values[:, None], c.w / np.hypot(c.s, j), rcond=None)[0]; d = b[early]; r = d.w.values - model(d, f2['P'], f2['e'], f2['ph']) @ q; o['early_chi2'] = ((r / np.hypot(d.s, j)) ** 2).sum(); o['early_rms'] = np.sqrt((r ** 2).mean()); X = model(c, f2['P'], f2['e'], f2['ph'])[:, :5]; ql = np.linalg.lstsq(np.c_[X, c.fov == 1], c.w, rcond=None)[0]; o['early_rms_noorbit'] = np.sqrt(((d.w.values - np.c_[model(d, f2['P'], f2['e'], f2['ph'])[:, :5], d.fov == 1] @ ql) ** 2).mean()); o['early_pred_err'] = np.nan
        return o
    except Exception as x: return dict(source_id=s, err=repr(x)[:100])
def inj(a):
    s, r, nt = a; R = []
    try:
        b = build.one(int(s)).sort_values('t').reset_index(drop=True); f, b, j, v, e = full(b, start=(r.P, r.e, r.ph)); g = np.r_[0, np.cumsum(np.diff(b.t.values) * 365.25 > 1)]; X = model(b, f['P'], f['e'], f['ph']); q = np.linalg.lstsq(X, b.w.values, rcond=None)[0]; lin = X[:, :5] @ q[:5]; res = f['res']
        for k in range(nt):
            for e0 in (0., .3, .6, .9):
                rng = np.random.default_rng([int(s) % 2 ** 31, k, int(e0 * 10)]); ci = rng.uniform(-1, 1); w, O = rng.uniform(0, 2 * np.pi, 2); ph = rng.random(); cw, sw, cO, sO = np.cos(w), np.sin(w), np.cos(O), np.sin(O); T = f['a'] * np.array([cw * cO - sw * sO * ci, cw * sO + sw * cO * ci, -sw * cO - cw * sO * ci, -sw * sO + cw * cO * ci]); c = b.copy(); c['w'] = lin + model(b, f['P'], e0, ph)[:, 5:9] @ T + res * rng.choice([-1, 1], g.max() + 1)[g]; h, c, j, v, er = full(c); R.append(dict(source_id=s, e0=e0, k=k, P0=f['P'], a0=f['a'], A0=f['a'] / f['plx'] / (f['P'] / 365.25) ** (2 / 3), n=len(c), **pack(v, er)))
    except Exception as x: R.append(dict(source_id=s, err=repr(x)[:100]))
    return R
if __name__ == '__main__':
    L = pd.read_csv(sys.argv[2]).drop_duplicates('source_id')
    if sys.argv[1] == 'real':
        with Pool(2) as p: R = pd.DataFrame(list(p.imap_unordered(real, L.source_id.tolist(), chunksize=2)))
        R.to_parquet(sys.argv[3])
    else:
        q = pd.read_parquet(sys.argv[3]).reset_index().drop(columns='index', errors='ignore').set_index('source_id'); q = q[q.P.notna()]
        with Pool(2) as p: R = pd.DataFrame(sum(p.imap_unordered(inj, [(s, q.loc[s], int(sys.argv[5]) if len(sys.argv) > 5 else 1) for s in L.source_id if s in q.index], chunksize=1), []))
        R.to_parquet(sys.argv[4])
    print(len(R), R.err.notna().sum() if 'err' in R else 0, 'RDFIT DONE')
