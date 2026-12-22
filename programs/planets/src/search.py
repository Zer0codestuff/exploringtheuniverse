"""Blind circular-orbit search on calibrated transits, one star at a time.
star nuisance = 5p motion (exact) + perspective uncertainty + calibration amplitude + colour term, the last three with Gaussian priors.
Statistic S = (N-p)/2 * ln(chi2_0/chi2_1): insensitive to the overall noise scale."""
import sys, os
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ.setdefault(v, '1')
sys.path.insert(0, 'programs/planets/src')
from calib import *
F = fgrid(20., 6000., 6)


class Star:
    def __init__(s, b, C, rv, ra, dec, cal=None, K=None, floor=0.03, order=1, sig_alpha=0.3, clip=5.):
        rvk = np.isfinite(rv); rv = rv if rvk else 0.
        b = b.reset_index(drop=True).copy(); s.T = np.zeros(len(b))
        if cal is not None: s.T = zmat(b, C, K)[0] @ cal; b['w'] = b.w - s.T
        b['T'] = s.T; bb, X, y, f = prep(b, rv, ra, dec, order=1, jit=floor, clip=clip + 3)
        p = f['p']; t = bb.t.values; sn, cs = np.sin(bb.th.values), np.cos(bb.th.values); X5 = base(bb, order)
        ex, pr = [], []
        if order == 1:                                                  # unknown part of the perspective acceleration
            g = -(sn * p[3] + cs * p[4]) * t ** 2 * p[2] * MAS / AU_KMS; ex.append(g); pr.append(1. if rvk else 60.)
        if cal is not None: ex.append(bb['T'].values); pr.append(sig_alpha)
        ex.append(bb.cf.values); pr.append(0.01)                         # mas per (mas um): colour term
        s.b, s.y0, s.X = bb, y, np.column_stack([X5] + ex); s.prior = np.r_[np.zeros(X5.shape[1]), 1 / np.array(pr)]
        s.e0 = np.hypot(bb.s.values, floor); s.n = len(bb); s.np = X5.shape[1]
        s.clip(clip); s.p = p

    def clip(s, c):
        for _ in range(4):
            r = s.fit()[2]; sg = max(1, 1.4826 * np.median(np.abs(r / s.e0))); k = np.abs(r) < c * sg * s.e0
            if k.all(): break
            s.b, s.y0, s.X, s.e0 = s.b[k].reset_index(drop=True), s.y0[k], s.X[k], s.e0[k]
        s.n = len(s.b)

    def aug(s, y=None):
        """append prior rows as pseudo-observations"""
        k = s.prior > 0; m = k.sum(); P = np.zeros((m, s.X.shape[1])); P[np.arange(m), np.where(k)[0]] = 1; z, ez = np.zeros(m), 1 / s.prior[k]
        h = getattr(s, 'hg', None)                                       # Hipparcos-Gaia mean proper motion (hra, hde, era, ede, tH, tG): last two rows
        if h is not None and s.X.shape[1] >= 5:
            H = np.zeros((2, s.X.shape[1])); H[0, 3] = H[1, 4] = 1; P = np.vstack([P, H]); z = np.r_[z, h[0], h[1]]; ez = np.r_[ez, h[2], h[3]]; m += 2
        return np.vstack([s.X, P]), np.r_[s.y0 if y is None else y, z], np.r_[s.e0, ez], m

    def fit(s, extra=None, y=None):
        X, y, e, m = s.aug(y)
        if extra is not None: X = np.column_stack([X, np.vstack([extra, np.zeros((m, extra.shape[1]))])])
        p, C, r, chi = solve(X, y, e); return p, C, r[:len(r) - m], chi

    def pg(s, y=None, f=F):
        """delta chi2(f) and S(f) for one or many y"""
        X, yy, e, m = s.aug(); Y = np.atleast_2d(s.y0 if y is None else y); Y = np.column_stack([Y, np.tile(yy[len(yy) - m:], (len(Y), 1))]) if m else Y
        W = 1 / e; Q, _ = np.linalg.qr(X * W[:, None]); b = s.b
        t = np.r_[b.t.values, np.zeros(m)]; sn = np.r_[np.sin(b.th.values), np.zeros(m)] * W; cs = np.r_[np.cos(b.th.values), np.zeros(m)] * W
        a = 2 * np.pi * np.outer(f, t); c_, s_ = np.cos(a), np.sin(a); A = np.stack([cs * c_, sn * c_, cs * s_, sn * s_], -1)
        A = A - np.einsum('nk,fkj->fnj', Q, np.einsum('nk,fnj->fkj', Q, A, optimize=True), optimize=True)
        G = np.einsum('fni,fnj->fij', A, A, optimize=True); G += 1e-7 * np.einsum('fii->f', G)[:, None, None] * np.eye(4)
        Yw = Y * W; Yw = Yw - (Yw @ Q) @ Q.T; c0 = (Yw ** 2).sum(1); B = np.einsum('fni,mn->fmi', A, Yw, optimize=True)
        D = np.einsum('fmi,fim->mf', B, np.linalg.solve(G, np.swapaxes(B, 1, 2)))
        nu = s.n - s.np - 4; return D, nu / 2 * np.log(c0[:, None] / np.maximum(c0[:, None] - D, 1e-9)), c0

    def orbit(s, P0, y=None, **k):
        X, y_, e, m = s.aug(y); b = pd.concat([s.b, s.b.iloc[:m]], ignore_index=True)
        # pseudo rows must not see the orbit: give them zero sine and cosine by an enormous error on a separate path
        return kfit_mask(b, X, y_, e, m, P0, **k)


def kfit_mask(b, X, y, e, m, P0, emax=0.9, eccs=(0.02, 0.3, 0.6)):
    y_ = y / e; W = 1 / e[:, None]; Q, _ = np.linalg.qr(X * W); yq = y_ - Q @ (Q.T @ y_); M = np.ones((len(b), 1)); M[len(b) - m:] = 0
    def res(q):
        A = kcols(b, np.exp(q[0]), emax / (1 + np.exp(-q[1])), q[2]) * M * W; A = A - Q @ (Q.T @ A)
        return yq - A @ np.linalg.lstsq(A, yq, rcond=1e-8)[0]
    best = None
    for ec in eccs:
        for ph in np.arange(4) / 4 if ec > 0.1 else (0.,):
            r = least_squares(res, [np.log(P0), np.log(ec / (emax - ec)), ph], method='lm', max_nfev=200)
            if best is None or r.cost < best.cost: best = r
    P, ec, ph = np.exp(best.x[0]), emax / (1 + np.exp(-best.x[1])), best.x[2] % 1
    p, C, r, chi = solve(np.column_stack([X, kcols(b, P, ec, ph) * M]), y, e); a, inc, om, Om = campbell(*p[-4:])
    return dict(P=P, e=ec, ph=ph, a=a, inc=inc, om=om, Om=Om, plx=p[2], chi=chi, r=r[:len(r) - m], p=p)


def mk_mass(plx, K):
    """Mann+2019 M_K - mass relation, valid 4 < M_K < 11"""
    x = K + 5 * np.log10(plx / 100) - 7.5; c = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
    return 10 ** np.polyval(c[::-1], x)
