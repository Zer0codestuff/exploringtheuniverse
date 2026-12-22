"""WITHDRAWN. Model-light check of the LMC runaway result: do the outward stars point back to one centre within their errors?
The comparison with "errors" is wrong: it ignores the unknown depth of each star. The LMC moves at about 440 km/s across the sky, so a star 10% nearer or farther seems to move
45 km/s sideways (6 to 9 deg at 300 km/s), more than the proper motion errors. See lib/direct.py of the node for the correct version, which is much weaker."""
import numpy as np, pandas as pd
from scipy.optimize import minimize
H = "nodes/lmc-hypervelocity-stars-from-disc/"; o = pd.read_csv(H + "outward_stars.csv"); K = 4.74047 * 49.6
sg = np.degrees(o.ep * K / o.v); print(len(o), "stars; direction error from the proper motion alone, median %.1f deg" % sg.median())
for name, s in (("all", o), ("precise (< 3 deg)", o[sg < 3]), ("precise, th > 8", o[(sg < 3) & (o.th > 8)]), ("v > 350", o[o.v > 350])):
    h = np.histogram(s.phi.abs(), [0, 5, 10, 15, 20])[0]; print("%-20s n %3d  |phi| 0-5, 5-10, 10-15, 15-20 deg: %s" % (name, len(s), h))
# impact parameter b = th * tan(phi) in degrees; a common shift of centre (2 parameters) and of motion (2 parameters) is fitted away with a robust loss
s = o[(sg < 4)].copy(); pa = np.radians(s.pa); ph = np.radians(s.phi); x, y = s.th * np.sin(pa), s.th * np.cos(pa)
best = None
for sign in (1, -1):                                                       # sign convention of phi is not documented in the table: take the better one
    u, v = s.v * np.sin(pa + sign * ph), s.v * np.cos(pa + sign * ph)
    def b(p): X, Y, U, V = x - p[0], y - p[1], u - p[2], v - p[3]; return (X * V - Y * U) / np.hypot(U, V)
    f = lambda p: np.abs(b(p)).sum() + .5 * (np.hypot(p[0], p[1]) / 1.0) ** 2 + .5 * (np.hypot(p[2], p[3]) / 10) ** 2
    r = min((minimize(f, q, method="Nelder-Mead", options=dict(maxiter=8000, fatol=1e-4)) for q in ([0, 0, 0, 0], [1, 0, 5, 5], [-1, 0, -5, 5], [0, 1, 5, -5], [0, -1, -5, -5])), key=lambda z: z.fun)
    if best is None or r.fun < best[0]: best = (r.fun, sign, r.x, b(r.x), b(np.zeros(4)))
B0, B = best[4], best[3]; eb = s.th * np.radians(sg[s.index])
print("precise stars %d; median |impact parameter| %.2f deg with the published centre, %.2f deg after moving the centre by (%.2f, %.2f) deg and its motion by (%.1f, %.1f) km/s; expected from errors %.2f deg" % (len(s), np.abs(B0).median(), np.abs(B).median(), *best[2], (.674 * eb).median()))
for r_ in (.5, 1, 2, 3, 5): print("   within %.1f deg: %.2f of the stars; a central source with these errors: %.2f" % (r_, (np.abs(B) < r_).mean(), np.mean([(np.abs(np.random.default_rng(i).normal(0, np.hypot(eb, .3))) < r_).mean() for i in range(200)])))
