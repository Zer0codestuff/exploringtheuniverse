"""blendprof.py source_id t0 tE u0   joint maximum (light AND positions together) for fixed blend g = other light / source light at the source position: ln L, theta_E, piE, mass."""
import sys; exec(open("programs/lensing/jointfit.py").read().split("import dynesty")[0])
def rpos(q, sv):
    A, x, yy, u2 = amp(q, t, dA); W = 1 / np.hypot(e, sv); D = (sA * x + cA * yy) / (u2 + 2) * A / (A + q[5]); Q, _ = np.linalg.qr(X5 * W[:, None]); r0 = y * W; r0 = r0 - Q @ (Q.T @ r0); D = D * W; D = D - Q @ (Q.T @ D); a = max((D @ r0) / (D @ D), 0.); return r0 - a * D, a, (D @ D) ** -.5
for sv in (0., .05, .1):
    ld = np.log(e ** 2 + sv ** 2).sum()
    for g in (0., .25, .5, 1., 2., 4., 8.):
        B = None
        for sg in (1, -1):
            for pp in (.05, .2, .5):
                for ph in np.arange(0, 6.2, .785):
                    fq = lambda z: [z[0] * h + t0, z[1], sg * abs(z[2]), z[3], z[4], g]; f_ = lambda z: np.r_[resid([*z, g], sg), rpos(fq(z), sv)[0]]; s_ = 1 / (1 + .3 * g)
                    r = least_squares(f_, [0., np.log(tE * (1 + .15 * g)), u0 * s_, pp * np.cos(ph), pp * np.sin(ph)], x_scale=[.3, .03, .1 * u0, .1, .1], max_nfev=40)
                    if B is None or r.cost < B.cost: B = r; SGN = sg
        sg = SGN; q = fq(B.x); rp, a, s = rpos(q, sv); L = phot(q); pi = np.hypot(q[3], q[4]); print("sv %.2f g %5.2f  light %.1f positions %.1f -2lnL %.1f | tE %.0f u0 %.2f piE (%.3f, %.3f) theta_E %.2f +- %.2f  M %.2f" % (sv, g, L, rp @ rp, L + rp @ rp + ld, np.exp(q[1]) / h, q[2], q[3], q[4], a, s, a / K / pi), flush=True)
