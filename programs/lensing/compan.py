"""Is the lens a companion of a catalogued neighbour? compan.py source_id plx pmra pmdec (of the neighbour). Fits the lens with mu and pi_rel fixed to the neighbour's values and compares with the free fit."""
import sys, os, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import nestA, ofit, look
from scipy.optimize import minimize
sid = int(sys.argv[1]); nb = np.array([float(x) for x in sys.argv[2:5]]); r = look.get(sid)[0]; D, S, m = nestA.setup(sid); b = ofit.fit(D, S, 1, m, mode=1.); W, X, y = D["W"], D["X"], D["y"]; z, d = np.empty(len(W)), np.empty(len(W))
from refine import lens_vec
def chi(q, th=None):
    G = D["G"]; k = m["g"]; A = np.empty(k.sum()); ofit.amp(q, *[G[i][k] for i in (0,)], G[3][k], G[4][k], A); f, w = G[1][k], G[2][k] / m["sg"]; fs = (w * w * A * f).sum() / (w * w * A * A).sum(); cg = (((f - fs * A) * w) ** 2).sum(); lens_vec(q, *D["V"], len(W), z, d); Z = X if th else np.vstack([X, z]); yy = y - (th or 0) * z; x, *_ = np.linalg.lstsq((Z * W).T, yy * W, rcond=None); return cg + (((yy - x @ Z) * W) ** 2).sum(), x
c0, x0 = chi(b["q"]); q = b["q"]; print("free chi2 %.1f" % c0, "phi %.2f rad" % (q[3] % (2 * np.pi)), "err %.2f" % b["ephi"], "mu %.1f" % (b["thE"] / b["tE"]), "source plx %.3f pm %.2f %.2f" % tuple(x0[[2, 3, 4]]))
def con(p, src, full=False):                                                          # p = t0, u0, theta_E ; mu vector (source minus lens) and pi_rel given
    dp = nb[0] - src[0]; mu = src[1:] - nb[1:]; th = abs(p[2]); q = np.array([p[0], np.log(th / np.hypot(*mu)), p[1], np.arctan2(mu[0], mu[1]), np.log(max(dp, 1e-3) / th)]); c, x = chi(q, th); return (c, x, q) if full else c
src = x0[[2, 3, 4]]
for it in range(3):
    F = [minimize(con, [q[0] + a, s * u, b["thE"] * f], args=(src,), method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-4, fatol=1e-3)) for a in (-.05, 0, .05) for s in (1, -1) for u in (2., 3., 4.) for f in (.8, 1.1)]; o = min(F, key=lambda f: f.fun); c, x, qq = con(o.x, src, True); src = x[[2, 3, 4]]
th = abs(o.x[2]); dp = nb[0] - src[0]; e = []
for h in (.02, -.02):
    p2 = minimize(lambda v: con([v[0], v[1], th * (1 + h)], src), o.x[:2], method="Nelder-Mead").fun - c; e.append(th * .02 / np.sqrt(max(p2, 1e-9)))
print("neighbour motion: chi2 %.1f  t0 %.3f u0 %.2f thE %.3f +- %.3f  pi_rel %.3f mu %.1f phi %.2f  M = %.3f +- %.3f" % (c, o.x[0], o.x[1], th, np.mean(e), dp, np.hypot(*(src[1:] - nb[1:])), qq[3] % (2 * np.pi), th ** 2 / 8.144 / dp, 2 * np.mean(e) * th / 8.144 / dp))
