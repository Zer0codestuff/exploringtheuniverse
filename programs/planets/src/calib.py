"""Empirical along-scan calibration for red dwarfs: joint weighted LSQ of star parameters (projected out) and
offsets c(fov, t) x basis(colour, AC position, colour factor). Robust (Huber) reweighting.
usage: calib.py transits.parquet stars.parquet out.npz"""
import sys; sys.path.insert(0, 'programs/planets/src')
from pl import *
BRK = [-2.79, -2.0786, -0.8583, 1.4210]                      # yr from J2017.5: AGIS start, decontamination 2015-06-03, 2016-08-22, refocus 2018-12-03
KN = 0.10


def knots(t0=-2.95, t1=2.60, dt=KN):
    """piecewise-linear knots, discontinuous at the instrument events"""
    E = [t0] + BRK[1:] + [t1]; K = []
    for a, b in zip(E[:-1], E[1:]):
        n = max(int(round((b - a) / dt)), 2); K.append(np.linspace(a, b, n + 1))
    return K


def hat(t, K):
    """(index0, index1, w0, w1) of the piecewise-linear basis"""
    off = np.r_[0, np.cumsum([len(k) for k in K])]; i0 = np.zeros(len(t), int); w1 = np.zeros(len(t))
    E = [k[0] for k in K][1:]; seg = np.searchsorted(E, t, 'right')
    for j, k in enumerate(K):
        m = seg == j; x = np.clip((t[m] - k[0]) / (k[1] - k[0]), 0, len(k) - 1 - 1e-9); i = x.astype(int)
        i0[m] = off[j] + i; w1[m] = x - i
    return i0, i0 + 1, 1 - w1, w1, off[-1]


def acpos(b): return (4 - b.row.values + (b.ac.values - 1000) / 2000) / 3.5


def basis(b, C):
    """K regressors multiplying the time-dependent offsets of each field of view"""
    x = np.full(len(b), C - 3.0); u = acpos(b)
    a = np.nan_to_num(b.acr.values); return np.column_stack([np.ones(len(b)), x, x * x, u, u * x, u * u, a, a * a - 0.3])


def zmat(b, C, K):
    i0, i1, w0, w1, nk = hat(b.t.values, K); B = basis(b, C); nb = B.shape[1]; N = len(b); f = b.fov.values.astype(int)
    Z = np.zeros((N, 2 * nk * nb)); r = np.arange(N)
    for j in range(nb):
        o = (f * nb + j) * nk; Z[r, o + i0] += w0 * B[:, j]; Z[r, o + i1] += w1 * B[:, j]
    return Z, nk, nb


def solve_calib(stars, K, order=2, iters=6, floor=0.030, lam=(0.15, 0.06), verbose=True):
    """stars: list of dict(b, C, rv, ra, dec, ...). lam = prior rms [mas] of a knot value and of knot-to-knot changes. Returns coefficient vector."""
    pre = []
    for s in stars:
        b = s['b']; p, C_, r, chi = solve(base(b, 1), b.w.values, np.hypot(b.s.values, .1))
        y = b.w.values - (nlcorr(b, geom(b, s['ra'], s['dec']), p[2], p[3], p[4], s['rv'], p[0], p[1]) if s['ra'] is not None else 0)
        X = base(b, order)
        Z, nk, nb = zmat(b, s['C'], K); pre.append([X, y, np.hypot(b.s.values, floor), Z])
    M = pre[0][3].shape[1]; c = np.zeros(M); R = np.zeros((M, M))
    off = np.cumsum([0] + [len(k) for k in K])
    for blk in range(M // off[-1]):
        amp = 1.0 if blk % nb == 0 else 0.5
        for a, z in zip(off[:-1], off[1:]):
            n = z - a; D = np.diff(np.eye(n), axis=0); o = blk * off[-1]
            R[o + a:o + z, o + a:o + z] += np.eye(n) / (lam[0] * amp) ** 2 + D.T @ D / (lam[1] * amp) ** 2
    w = [np.ones(len(p[1])) for p in pre]
    for it in range(iters):
        H = R.copy(); g = np.zeros(M); tot = []; ns = 0
        for q, (X, y, e, Z) in enumerate(pre):
            W = np.sqrt(w[q]) / e; Q, _ = np.linalg.qr(X * W[:, None]); A = Z * W[:, None]; v = y * W
            nz = np.abs(A).sum(0) > 0; A = A[:, nz]; A = A - Q @ (Q.T @ A); v = v - Q @ (Q.T @ v); ix = np.where(nz)[0]
            H[np.ix_(ix, ix)] += A.T @ A; g[ix] += A.T @ v
        c = np.linalg.solve(H, g)
        for q, (X, y, e, Z) in enumerate(pre):
            z = y - Z @ c; W = np.sqrt(w[q]) / e; p, *_ = np.linalg.lstsq(X * W[:, None], z * W, rcond=None); r = (z - X @ p) / e
            sg = max(1.0, 1.4826 * np.median(np.abs(r))); u = np.abs(r) / sg
            # stars with intrinsic excess scatter are down-weighted as a whole, outliers individually
            w[q] = np.minimum(1, 1.5 / np.maximum(u, 1e-9)) / sg ** 2; w[q][u > 6] = 1e-9; tot.append(sg)
        if verbose: print(it, 'median star scatter / noise model %.3f' % np.median(tot), flush=True)
    return c, H, np.array(tot)


def load_stars(tr, cat, cmin, cmax, gmin, gmax, nmin=30, maxjit=0.2):
    d = tr[tr.sid.isin(cat[(cat.C > cmin) & (cat.C < cmax) & (cat.G >= gmin) & (cat.G < gmax)].index)]; S = []
    for s, b in d.groupby('sid', sort=False):
        if len(b) < nmin: continue
        r = cat.loc[s]; b = b.reset_index(drop=True); rv = r.rv if np.isfinite(r.rv) else 0.
        try: b, X, y, f = prep(b, rv, r.ra, r.dec, order=3, jit=.05, clip=6)
        except Exception: continue
        if len(b) < nmin or 1.4826 * np.median(np.abs(f['r'])) > maxjit: continue
        S.append(dict(sid=s, b=b, C=r.C, rv=rv, ra=r.ra, dec=r.dec, G=r.G))
    return S
