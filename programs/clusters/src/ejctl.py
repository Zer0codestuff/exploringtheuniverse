"""Positive control: the published encounter of J0731+3717 with M15 from the published numbers (58 +117 -58 pc, 21 Myr, 541 km/s)."""
import sys, numpy as np; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
rng = np.random.default_rng(1); n = 20000; z = rng.standard_normal((9, n)); z[:, 0] = 0
S = dict(ra=112.86358, de=37.28453); C = (322.49304, 12.16700)
for m in O.MOD:
    for sun in O.SUN:
        s = O.cart(S["ra"], S["de"], 1.2952 + .0131 * z[0], 47.963 + .041 * z[1], -83.666 + .035 * z[2], 196.68 + 6.97 * z[3], sun); c = O.cart(*C, 10.709 + .0955 * z[4], -.659 + .024 * z[5], -3.803 + .024 * z[6], -107.0 + .2 * z[7], sun)
        t, a = O.run(s, -40, .1, m); _, b = O.run(c, -40, .1, m); q, tt, v = O.closest(a, b, t); print(m, sun, "nominal %.0f pc at %.1f Myr, %.0f km/s" % (q[0], tt[0], v[0]), "MC 16/50/84", np.percentile(q, [16, 50, 84]).round(), "inside rt", round((q < 132.1).mean(), 3), "VGSR", round(np.sqrt((s[3:, 0]**2).sum()), 1))
