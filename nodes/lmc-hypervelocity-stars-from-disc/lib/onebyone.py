"""One star with full motion: did it leave the centre or the disc of the LMC? Phase-space density of both sources along the backward orbit, averaged over the measurement errors by adaptive importance sampling."""
import numpy as np, pandas as pd; from scipy.stats import chi2
def like(s, r, N, g, pw=3., sig=.5, tmax=400.):
    """r: ra dec D eD pmra pmdec epr epd cr rv erv. Returns ln density for the centre (blurred by sig kpc) and for the disc (same law of ejection speeds v^-pw, 250 to 1200 km/s), Han et al.'s p-value for the centre, ejection speed from the disc"""
    mu = np.array([r.D, r.pmra, r.pmdec, r.rv]); C = np.diag([r.eD**2, r.epr**2, r.epd**2, r.erv**2]); C[1, 2] = C[2, 1] = r.cr * r.epr * r.epd; ln = lambda z, m, c: -.5 * np.einsum("ij,jk,ik->i", z - m, np.linalg.inv(c), z - m) - .5 * np.linalg.slogdet(c)[1]
    comp, Z, O, B = [(mu, C)], [], [], []
    for it in range(4):
        z = g.multivariate_normal(*comp[-1], N); z[:, 0] = np.maximum(z[:, 0], 15); x, v = s.gc(np.full(N, r.ra), np.full(N, r.dec), *z.T); d, q = s.back(x, v, sig=sig, pw=pw, tmax=tmax); Z.append(z); O.append(d); B.append(q)
        if it == 0: c = np.cov(q[:, 3:].T); m3 = q[:, 3:].mean(0); p = chi2.sf(m3 @ np.linalg.solve(c, m3), 3); miss = np.median(q[:, 0])
        if it < 3: zz, qq = np.vstack(Z), np.vstack(B); sc = ln(zz, mu, C) - .5 * (qq[:, 0] / (1.5 / (it + 1)))**2 - 1e3 * (qq[:, 1] > tmax); w = np.exp(sc - sc.max()); w /= w.sum(); m = w @ zz; comp.append((m, (zz - m).T @ ((zz - m) * w[:, None]) * 1.8 + np.diag([.3, 1e-3, 1e-3, .5])**2))
    Z, O = np.vstack(Z), np.vstack(O); lp = np.logaddexp.reduce([ln(Z, m, c) for m, c in comp], axis=0) - np.log(len(comp)); w = np.exp(ln(Z, mu, C) - lp) * (Z[:, 0] / r.D)**4 / len(Z); a, b, c = O.T * w
    return dict(lcen=np.log(max(a.sum(), 1e-300)), ldisc=np.log(max(b.sum(), 1e-300)), pcen=p, miss=miss, vdisc=c.sum() / max(b.sum(), 1e-300))
