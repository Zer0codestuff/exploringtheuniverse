"""Roche light curve of a close binary (circular, synchronous): two tidally distorted stars as surface elements, gravity and limb darkening, simple reflection, mutual eclipses by ray casting, third light.
roche.lc(ph, i[deg], q, f1, f2, sb, l3, g1, g2, alb): f = fill-out of the lobe radius (1 = lobe filled); sb = surface brightness of star 2 / star 1. usage: roche.py sid P  (fits the folded TESS curve)"""
import sys, numpy as np, pandas as pd; from scipy.optimize import brentq, least_squares
def pot(x, y, z, q): r1 = np.sqrt(x * x + y * y + z * z); r2 = np.sqrt((1 - x) ** 2 + y * y + z * z); return 1 / r1 + q * (1 / r2 - x) + (1 + q) / 2 * (x * x + y * y)
def l1(q): return brentq(lambda x: -1 / x ** 2 + q / (1 - x) ** 2 - q + (1 + q) * x, .05, .95)
NT, NP_ = 22, 44; TH = (np.arange(NT) + .5) * np.pi / NT; PH = (np.arange(NP_) + .5) * 2 * np.pi / NP_; TT, PP = [a.ravel() for a in np.meshgrid(TH, PH, indexing='ij')]; U = np.array([np.cos(TT), np.sin(TT) * np.cos(PP), np.sin(TT) * np.sin(PP)])     # polar axis along the line of centres
def surf(q, f):
    """star at the origin, companion of mass q at x=1; f times the lobe point radius along x defines the potential"""
    xl = l1(q); W = pot(f * xl, 0, 0, q); r = np.full(U.shape[1], .5 * f * xl)
    lo, hi = np.full(U.shape[1], 1e-3), np.full(U.shape[1], f * xl)
    for _ in range(34): r = (lo + hi) / 2; k = pot(*(U * r), q) > W; lo, hi = np.where(k, r, lo), np.where(k, hi, r)
    X = U * r; h = 1e-5; G = -np.array([(pot(X[0] + h * (j == 0), X[1] + h * (j == 1), X[2] + h * (j == 2), q) - pot(X[0] - h * (j == 0), X[1] - h * (j == 1), X[2] - h * (j == 2), q)) / 2 / h for j in range(3)]); g = np.sqrt((G ** 2).sum(0)); n = G / g; dA = r ** 2 * np.sin(TT) * (np.pi / NT) * (2 * np.pi / NP_) / np.maximum((n * U).sum(0), .2); return X, n, g, dA, W
def lc(ph, inc, q, f1, f2, sb, l3=0., g1=1., g2=1., alb=.5, u1=.45, u2=.5):
    X1, n1, a1, d1, W1 = surf(q, f1); X2, n2, a2, d2, W2 = surf(1 / q, f2); X2 = X2 * np.array([-1, -1, 1])[:, None] + np.array([1, 0, 0])[:, None]; n2 = n2 * np.array([-1, -1, 1])[:, None]
    B1 = (a1 / np.average(a1, weights=d1)) ** g1; B2 = sb * (a2 / np.average(a2, weights=d2)) ** g2; L1, L2 = (B1 * d1).sum(), (B2 * d2).sum(); c1 = np.array([0., 0, 0]); c2 = np.array([1., 0, 0])
    def refl(X, n, c, L): v = c[:, None] - X; r = np.sqrt((v ** 2).sum(0)); return alb * L * np.maximum((v * n).sum(0) / r, 0) / (np.pi * r ** 2) / 4 * 1.
    B1 = B1 + refl(X1, n1, c2, L2); B2 = B2 + refl(X2, n2, c1, L1); si, ci = np.sin(np.radians(inc)), np.cos(np.radians(inc)); F = np.empty(len(ph)); s = np.linspace(.02, 1.5, 46)
    for j, p in enumerate(2 * np.pi * np.asarray(ph)):
        # phase 0: star 2 in front of star 1 (observer along +x at phase 0)
        o = np.array([si * np.cos(p), si * np.sin(p), ci]); f = 0
        for X, n, B, d, u, oth in ((X1, n1, B1, d1, u1, 2), (X2, n2, B2, d2, u2, 1)):
            mu = o @ n; k = mu > 0; Y = X[:, k]; c = c2 if oth == 2 else c1; t = o @ (c[:, None] - Y); b2 = ((c[:, None] - Y) ** 2).sum(0) - t ** 2; m = (t > 0) & (b2 < .36); vis = np.ones(k.sum())
            if m.any():
                tt = np.clip(t[m], 0, None)[:, None] + np.linspace(-.35, .35, 29); Z = Y[:, m][:, :, None] + o[:, None, None] * tt
                if oth == 2: x = 1 - Z[0]; Wm = pot(x, -Z[1], Z[2], 1 / q).max(1); near = 1.; e = (Wm - W2) / 1.
                else: Wm = np.where(Z[0] < .999, pot(Z[0], Z[1], Z[2], q), 0).max(1); e = Wm - W1
                vis[m] = np.clip(.5 - e / .16, 0, 1)      # soft edge, about one element wide
            f += (B[k] * d[k] * mu[k] * (1 - u * (1 - mu[k])) * vis).sum()
        F[j] = f
    F = F / F.max(); return F * (1 - l3) + l3
def folded(sid, P, nb=100):
    d = pd.read_parquet(f'data/planets/eb/lc/{sid}.parquet'); t = pd.read_csv(f'data/planets/eb/etv/{sid}.csv'); L = []
    d = d[d.sec.isin(t.sec)]; T = d.t.values - np.interp(d.t.values, t.t.values, t.dt.values) / 86400; ph = (T / P) % 1; b = np.floor(ph * nb).astype(int)
    for s, i in d.groupby('sec').indices.items():
        f = d.f.values[i]; f = f / np.percentile(f, 95); v = pd.Series(f).groupby(b[i]).median().reindex(range(nb)).values; L.append(v)
    L = np.array(L); L = L[np.isfinite(L).all(1)]; m = np.median(L, 0); return (np.arange(nb) + .5) / nb, m, L.std(0), L
if __name__ == '__main__':
    sid, P = int(sys.argv[1]), pd.read_csv(f'data/planets/eb/etv/{sys.argv[1]}.csv').P.iloc[0]; x, m, sd, L = folded(sid, P); p0 = x[m.argmin()]; print('P', P, 'sectors', len(L), 'depths', 1 - m.min(), 'sector scatter', sd.mean().round(5)); rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0); R = []
    names = 'inc q f1 f2 sb l3 g1 g2 alb dph norm'.split(); lo = [50, .1, .4, .4, .05, 0, .2, .2, 0, -.02, .95]; hi = [90, 2., .999, .999, 1.5, .5, 1.6, 1.6, 2., .02, 1.05]
    fn = lambda v: (v[10] * lc(x - p0 - v[9], *v[:9]) - m) / .002
    for k in range(10):
        v0 = [rng.uniform(65, 88), rng.uniform(.2, 1), rng.uniform(.6, .95), rng.uniform(.6, .99), rng.uniform(.1, .6), rng.uniform(0, .15), 1, .5, .7, 0, 1.]; r = least_squares(fn, v0, bounds=(lo, hi), x_scale=[3, .1, .05, .05, .1, .05, .3, .3, .3, .002, .005], diff_step=3e-3, max_nfev=40); R.append((2 * r.cost, r.x)); print(round(2 * r.cost, 1), 'rms %.5f' % (r.fun.std() * .002), ' '.join('%s %.3f' % z for z in zip(names, r.x)), flush=True)
    np.save(f'programs/planets/out/roche_{sid}.npy', np.array([np.r_[c, v] for c, v in R]))
