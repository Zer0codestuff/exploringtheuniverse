"""Mixture fit of gamma per acceleration bin. Templates cached in data/dynamics/wbtmpl.npz.
fit_bin(x, psi, sig, tmpl_triple, fc) marginalises over the eccentricity slope alpha and the residual triple fraction f3 with flat priors."""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbmodel as W
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); F = ROOT + "/data/dynamics/wbtmpl_e.npz"
BETA = np.array([.70, .60, .55, .38, .20])                  # local slope of the semi-major-axis function, dN/dlog a ~ a^-beta, per acceleration bin (from separations only)
GAM = np.arange(.6, 2.2001, .04); SC = np.array([0, .02, .05, .10, .20]); SM = np.array([.012, .035, .073, .145]); AP = np.array([0, 1, 1.5, 2, 2.5, 3., 4.]); WC = np.array([0, .1, .2, .3, .4]); EC = .7       # p(e) = (1-w) (1+alpha) e^alpha + w U(0, EC): grid of alpha and w, flattened on axis 0 of the templates
ALV = np.repeat(AP, len(WC)); WCV = np.tile(WC, len(AP)); F3 = np.linspace(0, .7, 36)
GB = np.array([-11.6, -10., -9.5, -9., -8., -6.])           # log10 projected Newtonian acceleration [m/s^2]; the last bin is the control
XB = np.r_[np.arange(0, 1.6, .05), np.arange(1.6, 3, .1), np.arange(3, 5.01, .25)]; PB = np.linspace(0, 90, 7)
G_SI = lambda M, s: 5.930e-3 * M / s ** 2                     # GMsun/AU^2 in m/s^2


def h2(v, sc, sg, rng):
    z = v * sc + rng.standard_normal(v.shape) * sg; h = np.histogram2d(np.hypot(z[:, 0], z[:, 1]), np.degrees(np.arctan2(np.abs(z[:, 1]), np.abs(z[:, 0]))), [XB, PB])[0]
    return (h + 1e-3) / (h.sum() + 1e-3 * h.size)            # normalised on the window x < 5


def _bin1(ab):
    a, be = ab; n = 200000; rng = np.random.default_rng([5, int(100 * a + 1000), int(100 * be)]); T = np.empty((len(GAM), 4, len(XB) - 1, len(PB) - 1), np.float32)
    v = W.orb(rng, n, a, be, EC if a < -1 else 0)
    for g, ga in enumerate(GAM):
        for s in range(4): T[g, s] = h2(v, np.sqrt(ga), SM[s], rng)
    return T


def binaries(beta=None, nproc=5):
    """Array [bin][alpha, gamma, noise class, x, psi]; cached for the default slopes."""
    if beta is None and os.path.exists(F): return np.load(F)["T"]
    import multiprocessing as mp
    b = BETA if beta is None else np.asarray(beta)
    with mp.get_context("spawn").Pool(nproc) as p: T = np.array(p.map(_bin1, [(a, x) for x in b for a in [*AP, -9]], 1))
    T = T.reshape(len(b), len(AP) + 1, *T.shape[1:]); T = np.stack([(1 - w) * T[:, i] + w * T[:, -1] for i in range(len(AP)) for w in WC], 1)
    if beta is None: np.savez(F, T=T)
    return T


def triples(s, M1, M2, dist, thr, seed=6, n=400000, **kw):
    """Residual-triple template per gamma and noise class for a set of pairs (arrays resampled)."""
    rng = np.random.default_rng(seed); i = rng.integers(0, len(s), n); u = rng.uniform(0, 1, (n, 5)); u[:, 0] = W.edist(rng, n, 1.0); v = W.orbits(u); th = thr[i] if np.ndim(thr) else thr
    T = np.empty((len(GAM), 4, len(XB) - 1, len(PB) - 1), np.float32); w, k, ok = W.triples(rng, v, M1[i], M2[i], s[i], dist[i], th, **kw); d = (w - v)[k]; v = v[k]
    for g, ga in enumerate(GAM):
        for c in range(4): T[g, c] = h2(v * np.sqrt(ga) + d, 1., SM[c], rng)
    return T, k.sum() / ok.sum()


CH = np.outer(np.diff(XB ** 2), np.ones(len(PB) - 1)); CH /= CH.sum()


def fit_bin(x, psi, sig, TB, TT, fc=0.0, full=False, xmax=5.0, f3max=.7):
    sc = np.clip(np.digitize(sig, SC) - 1, 0, 3); L = 0; keep = XB[1:] <= xmax + 1e-9; f3 = F3[F3 <= f3max + 1e-9]
    for c in range(4):
        k = sc == c
        if not k.any(): continue
        H = np.histogram2d(x[k], psi[k], [XB, PB])[0][keep]; j = H > 0; h = H[j]; nb, nt, nc = (t[..., keep, :].sum((-1, -2)) for t in (TB[:, :, c], TT[:, c], CH))
        b = TB[:, :, c][..., keep, :][..., j] / nb[..., None]; t = TT[:, c][:, keep, :][..., j] / nt[:, None]; ch = CH[keep][j] / nc
        for m, f in enumerate(f3):
            if c == 0 or np.isscalar(L): L = np.zeros((len(TB), len(GAM), len(f3))) if np.isscalar(L) else L
            L[:, :, m] += (np.log((1 - fc) * ((1 - f) * b + f * t[None]) + fc * ch) * h).sum(-1)
    p = np.exp(L - L.max()); pg = p.sum((0, 2)); pg /= pg.sum(); cd = np.cumsum(pg); q = np.interp([.16, .5, .84], cd - pg / 2, GAM); pa = p.sum((1, 2)); pf = p.sum((0, 1))
    r = dict(gamma=q[1], lo=q[0], hi=q[2], alpha=(pa * ALV).sum() / pa.sum(), wc=(pa * WCV).sum() / pa.sum(), f3=(pf * f3).sum() / pf.sum(), n=len(x), lnL=L.max(), pg=pg); return (r, L) if full else r


if __name__ == "__main__":
    t = time.time(); T = binaries(); print("binary templates", T.shape, "%.0fs" % (time.time() - t))
