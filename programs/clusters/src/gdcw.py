"""Round 9b: wide part 7.05 km/s (cold dark matter) against 3.28 (warm, 5.5 and 7 keV) of Carlberg+ 2026, likelihood ratio on the same stars; errors, floor, pairs and field stars included. Positive = quieter model better."""
import numpy as np; from scipy.optimize import minimize
z = np.load("data/clusters/r10/two.npz"); g = lambda r, s: np.exp(-.5 * (r / s)**2) / s / 2.50663
def nl(p, x, e, wide, share, fb, sb=12.):
    a = min(np.exp(p[0]), wide); w = share if share else 1 / (1 + np.exp(-p[3])); b = 1 / (1 + np.exp(-p[2])); f = lambda s: (1 - fb) * g(x - p[1], np.hypot(e, s)) + fb * g(x - p[1], np.sqrt(e * e + s * s + sb * sb)); return -np.log((1 - b) * ((1 - w) * f(a) + w * f(wide)) + b / 60).sum() + .5 * ((p[2] + 3.2) / .7)**2 + (0 if share else .5 * ((p[3] + .5) / .8)**2)
fit = lambda *a: min(minimize(nl, [q, 0, -3.2, -.5], args=a, method="Nelder-Mead", options=dict(maxiter=3000)).fun for q in (-1, .7))
def ratio(x, e, fb, share): return fit(x, e, 7.05, share, fb) - fit(x, e, 3.28, share, fb)
rng = np.random.default_rng(3)
def mock(e, wide, fb, share=.37): n = len(e); w = rng.random(n) < share; y = rng.normal(size=n) * np.where(w, wide, .9) + rng.normal(size=n) * e + (rng.random(n) < fb) * 12 * rng.normal(size=n); y = np.where(rng.random(n) < .043, rng.uniform(-30, 30, n), y); return y
for lab, x, e, fb in [("across", z["u"], z["eU"], 0.)] + [("sight, floor %.2f pairs %.2f" % (f, b), z["v"], np.hypot(z["eV"], f), b) for f, b in ((0, 0), (1.36, 0), (0, .06), (1., .06), (1.36, .03), (1.36, .06), (1.65, .06))]:
    r = ratio(x, e, fb, .37); M = {}
    for wd in (3.28, 7.05): 
        q = []
        for _ in range(120): y = mock(e, wd, fb); k = np.abs(y) < 30; q.append(ratio(y[k], e[k], fb, .37))
        M[wd] = np.array(q)
    print("%-30s ln ratio %+.1f (share free %+.1f) | artificial warm: %+.1f (%.1f to %.1f), cold: %+.1f (%.1f to %.1f); cold gives >= data in %.3f, warm gives <= data in %.3f" % (lab, r, ratio(x, e, fb, None), np.median(M[3.28]), *np.percentile(M[3.28], [5, 95]), np.median(M[7.05]), *np.percentile(M[7.05], [5, 95]), np.mean(M[7.05] >= r), np.mean(M[3.28] <= r)), flush=True)
