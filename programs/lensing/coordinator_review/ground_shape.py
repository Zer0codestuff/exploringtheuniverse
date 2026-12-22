"""Coordinator check of the ground confirmation with my own Gaia-only fit: does the forecast peak at the right TIME? Amplitude is refitted after sliding the forecast in time by up to +-2 yr; and against a free sinusoid and a parabola."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, 'nodes/position-led-microlensing-dr4'); import verify as V; from scipy.optimize import least_squares
for s in (1823388856154896768, 5913863963069914368, 1784457073519965824, 1995583578305878528):
    a, g = V.a_[V.a_.source_id == s], V.g_[V.g_.source_id == s]; t = a.t.values; S, C = np.sin(a.scan_angle.values), np.cos(a.scan_angle.values); X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]); e = a.sigma.values; G = 1e3 * (g.mag.median() - g.mag.values); eg = np.hypot(1e3 * g.err.values, 1)
    def f(q):
        x, y = V.u(q, t, a.pE.values, a.pN.values); X = np.column_stack([X5, (S * x + C * y) / (x * x + y * y + 2)]) / e[:, None]; r = a.w.values / e; r = r - X @ np.linalg.lstsq(X, r, rcond=None)[0]; m = G - V.mag(q, g.t.values, g.pE.values, g.pN.values); return np.r_[r, np.clip((m - np.median(m)) / eg, -8, 8)]
    q0 = V.START[s]; q = min((least_squares(f, [q0[0], np.log(q0[1]), sg * q0[2], q0[3] * np.sin(h), q0[3] * np.cos(h)], x_scale=[.02, .1, .1, .1, .1], max_nfev=200) for sg in (1, -1) for h in np.arange(0, 6.2, .8)), key=lambda r: r.cost).x
    print(s, 'my Gaia-only fit: t0 %.3f' % (2017.5 + q[0]))
    for lab, z in V.z_[V.z_.source_id == s].groupby('series'):
        tt = z.t.values; y = z.star.values.astype(float); k = np.isfinite(y) & (abs(y) < 700); cam = pd.get_dummies(z.camera).values.astype(float); cam = cam[:, cam.sum(0) > 8]; k &= cam.sum(1) > 0; E, N = V.sun(tt, *V.POS[s]); w = np.sqrt(np.minimum(z.n.values, 4.)); sg = 1.48 * np.median(abs((y - np.median(y[k])) * w)[k]) 
        def amp(m, y=y, k0=k):
            k = k0.copy(); A = np.column_stack([-m, cam]) if m is not None else cam
            for _ in range(5): c = np.linalg.lstsq(A[k] * w[k, None], y[k] * w[k], rcond=None)[0]; r = (y - A @ c) * w; k = k0 & (abs(r) < 5 * 1.48 * np.median(abs(r[k])))
            return c[0], np.clip(r[k0] / (1.48 * np.median(abs(r[k]))), -5, 5), 1.48 * np.median(abs(r[k]))
        sh = V.s_[(V.s_.source_id == s) & (V.s_.series == lab)].share.iloc[0]; L = lambda d: 2500 * np.log10(sh * (10 ** (V.mag(np.r_[q[0] + d, q[1:]], tt, E, N) / 2500) - 1) + 1); D = np.arange(-2, 2.01, .1); sc = amp(L(0))[2]
        def chi(m): A = np.column_stack([-m, cam]) if m is not None else cam; k0 = k; c = np.linalg.lstsq(A[k0] * w[k0, None], np.clip(y[k0], -700, 700) * w[k0], rcond=None)[0]; r = (y - A @ c)[k0] * w[k0] / sc; return np.minimum(r ** 2, 25).sum(), c[0]
        H = np.array([chi(L(d)) for d in D]); b = np.where(H[:, 1] > 0, H[:, 0], np.inf).argmin(); print('  %-9s n %4d, forecast range %.0f mmag, amplitude %.2f; chi2 without event %.0f, forecast %.0f, best time shift %+.1f yr (chi2 %.0f, amplitude %.2f)' % (lab, k.sum(), np.ptp(L(0)), amp(L(0))[0], chi(None)[0], chi(L(0))[0], D[b], H[b, 0], H[b, 1]))
