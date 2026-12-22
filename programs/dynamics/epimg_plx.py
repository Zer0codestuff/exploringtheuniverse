"""Does the companion of HD 7977 share its parallax? Adds a relative parallax term to the straight relative track. 0 = bound companion, -13.3 mas = distant background star."""
import os, sys, numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import epimg_fit as F, ephem
from scipy.optimize import minimize


def run(p0=(-196.3, -121.1, -5.57, -.06)):
    z = np.load(F.LSF); s = F.Star(F.T, z["C"], lambda x: np.interp(np.abs(x), np.arange(12) * 50 + 25., z["sp"])); e, n, _ = ephem.triad(np.array([20.131652]), np.array([61.882522])); P = ephem.pos(ephem.tcb(s.d["tid"])); P = P if P.shape[-1] == 3 else P.T; pf = -(P @ e[0]) * np.sin(s.th) - (P @ n[0]) * np.cos(s.th); base = s.off
    def chi(dp):
        s.off = lambda p: base(p) + dp * pf; o = minimize(lambda q: -s.lin(q)[0], p0, method="Nelder-Mead", options=dict(initial_simplex=np.array(p0) + np.vstack([np.zeros(4), np.diag([6, 6, 3, 3])]), xatol=.1, fatol=.1, maxiter=220)); return s.lin(o.x)[0]
    x = np.array([-13.3, -4, 0, 4]); c = np.array([chi(v) for v in x]); a = np.polyfit(x[1:], c[1:], 2); m = -a[1] / 2 / a[0]; return x, c, m, 1 / np.sqrt(-a[0]), pf


if __name__ == "__main__":
    x, c, m, e, pf = run(); print("parallax factor rms %.2f; delta chi2 at relative parallax" % pf.std(), dict(zip(x.tolist(), c.round(1).tolist()))); print("relative parallax %.1f +- %.1f mas (formal; multiply the error by 1.8)" % (m, e))
