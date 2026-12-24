"""Expected number of quasar pairs made by black holes of one mass, and the limit on their share of the dark matter."""
import os, numpy as np, pandas as pd; from scipy.stats import poisson, beta; from scipy.optimize import brentq, minimize; from astropy.cosmology import Planck18 as C
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = HERE + "/data/"; c = 299792.458; AS = 206264.806; GN = 4.30091e-9; UM = 4.
zg = np.linspace(0, 7, 3000); dc = C.comoving_distance(zg).value; RHO = C.critical_density0.to("Msun/Mpc3").value * C.Odm0
def counts(m): return 1 / (10 ** (.4 * (-1.3 + 1) * (m - 19.1)) + 10 ** (.4 * (-3.2 + 1) * (m - 19.1)))      # quasars per magnitude
def tau(z):
    """optical depth inside one Einstein radius if all dark matter were point masses"""
    x = np.linspace(1e-4, z, 4000); s = np.interp(z, zg, dc); l = np.interp(x, zg, dc); return np.trapezoid(1.5 * C.Odm0 * C.H0.value / c * (1 + x) ** 2 / C.efunc(x) * (l / (1 + x)) * ((s - l) / (1 + z)) / (s / (1 + z)), x)
def draw(z, G, N, n, rg):
    """n random lenses within 4 Einstein radii of random quasars; w = expected number for f = 1"""
    j = rg.integers(len(z), size=n); z, G = np.clip(z[j], .8, 6.5), G[j]; X = np.interp(z, zg, dc); x = rg.random(n); zl = np.interp(x * X, dc, zg); u = UM * np.sqrt(rg.random(n)); t2 = 4 * GN / c ** 2 * (1 - x) / (x * X) * (1 + zl)
    r = np.sqrt(u * u + 4); mt = (u * u + 2) / (u * r); return dict(G=G, u=u, w=RHO * X * (x * X) ** 2 * np.pi * UM ** 2 * t2 / n * N, unit=np.sqrt(t2) * AS * 1000 * r, mt=mt, share=.5 * (1 - 1 / mt))
def feat(D, f, G): x, y, g = (D - 130) / 50, (f - .35) / .1, (G - 19) / .7; return np.c_[np.ones(len(x)), x, x * x, x ** 3, y, y * y, g, g * g, x * g, x * y]
def passes(d): return (d.amp > .5) & (d.pair > 150) & (d.pair - d.blur > 50) & (d.rchi < 2) & d.sep.between(60, 200) & (d.fit_f > .2)
class Efficiency:
    def __init__(s, d):
        d = d[d.D.between(60, 200) & (d.f > .2)]; y = passes(d).values.astype(float); X = feat(d.D.values, d.f.values, d.G.values); s.n, s.mean = len(y), y.mean()
        s.b = minimize(lambda b: np.logaddexp(0, X @ b).sum() - (y * (X @ b)).sum() + .05 * (b[1:] ** 2).sum(), np.zeros(X.shape[1])).x
    def __call__(s, D, f, G): return np.where((D > 60) & (D < 200) & (f > .2), np.interp(D, [150, 200], [1, .75]) / (1 + np.exp(-np.clip(feat(D, f, np.clip(G, 17.4, 20)) @ s.b, -30, 30))), 0)
def expected(q, E, lgM, bias=True): D = q["unit"] * 10 ** (lgM / 2); return (q["w"] * E(D, q["share"], q["G"]) * (counts(q["G"] + 2.5 * np.log10(q["mt"])) / counts(q["G"]) if bias else 1)).sum()
t = np.linspace(-4, 4, 161); W0 = np.exp(-.5 * t ** 2); W0 /= W0.sum(); XB = beta(6, 4).ppf((np.arange(40) + .5) / 40)      # chance that a real pair is in the photometric sample: 5 of 8 known ones, data/known_pairs.csv
def limit(N, a, b=0., sig=.30, cl=.95):
    """largest f for which N or fewer pairs still have a chance of 5%; a, b = expected for f = 1 in the spectroscopic and the photometric sample; model error sig (lognormal) and the error of the 5 of 8 marginalised"""
    x = XB if b else np.ones(1); return brentq(lambda f: np.mean([(W0 * poisson.cdf(N, f * (a + b * v) * np.exp(sig * t))).sum() for v in x]) - (1 - cl), 1e-7, 1e3 / (a + b))
