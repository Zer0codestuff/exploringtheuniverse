"""Expected number of tight lenses (60 to 200 mas, share > 0.2, caught by the table) with three measured velocity dispersion functions and with dust in the discs.
Bernardi 2010 (arXiv:0910.1093, table B4, 'All'), Hasan & Crain 2019 (arXiv:1904.00486, table 1, spectroscopic and photometric dispersions), Chae 2010 (as printed in Oguri 2012, arXiv:1203.1088), early types: Choi 2007.
Discs = all minus early types. Dust slab: face-on central B optical depth tau (Driver et al. 2007, arXiv:0704.2140: 3.8 +- 0.7), random inclination, lognormal scatter 0.3 dex, Calzetti-like curve A(l)/A(B) = (440 nm / l)^0.9 at the rest wavelength of G (620 nm)."""
import sys, io, contextlib; sys.path.insert(0, "programs/lensing"); import numpy as np
with contextlib.redirect_stdout(io.StringIO()): import census as K
from lenscast import vdf, counts; from scipy.special import gamma
s, G = K.sg, K.G; l = np.array([1.9, 2., 2.06, 2.1, 2.16, 2.2, 2.26, 2.3, 2.36, 2.4, 2.46, 2.5, 2.6]); a = np.array([1.703e-2, 1.188e-2, 1.004e-2, 9.111e-3, 8.578e-3, 6.105e-3, 4.992e-3, 3.990e-3, 2.633e-3, 1.821e-3, 6.687e-4, 2.559e-4, 2.77e-5]); b = np.array([1.448e-2, 1.125e-2, 1.01e-2, 1.082e-2, 8.721e-3, 5.24e-3, 4.471e-3, 3.552e-3, 1.816e-3, 9.529e-4, 2.486e-4, 1.082e-4, 1.451e-5])
def tab(y): v = np.interp(np.log10(s), l, np.log(y)); v = np.where(np.log10(s) > 2.6, -50, v); return np.exp(v) / np.log(10)
g = lambda x: gamma(x); ch = lambda: 7.4e-2 * .343 * (.956 * (s / 100) ** .69 + .044 * g(.69 / 2.01) / g(6.61 / 2.01) * (s / 100) ** 6.61) * np.exp(-(s / 100) ** 2.01) * 2.01 / g(.69 / 2.01)
F = {"Bernardi 2010, all": vdf(s, "all"), "Hasan+Crain 2019, spectra": tab(a), "Hasan+Crain 2019, photometric": tab(b), "Chae 2010, all": ch(), "Choi 2007, early only": vdf(s, "early")}
R = np.random.default_rng(5); ci = R.random(len(s)).clip(.1, 1); sc = 10 ** R.normal(0, .3, len(s)); mu = K.muc; sel = K.sel; early = F["Choi 2007, early only"]
def vis(tau):      # bias with dust over bias without dust
    A = 1.086 * tau * sc / ci * (440 * (1 + K.zl) / 620) ** .9; return counts(G + 2.5 * np.log10(mu) - A) / counts(G + 2.5 * np.log10(mu)) if tau else np.ones(len(s))
sq = lambda n: (K.base * n * K.b2)[K.ok].sum() / K.n0 * 50836
print("expected and caught in the present sample (174,679 quasars); SQLS = wide lenses predicted, 26 found; last column scaled to 26")
print("%-32s %5s | %6s %6s %6s %6s | %s" % ("velocity function", "SQLS", "tau 0", "0.5", "1", "3.8", "discs in the clear number, %"))
for k, n in F.items():
    e = np.minimum(early, n); d = n - e; w = K.base * K.bias * K.p; m = [((w * (e + d * vis(t)))[sel]).sum() for t in (0, .5, 1, 3.8)]; print("%-32s %5.1f | %6.1f %6.1f %6.1f %6.1f | %.0f   scaled %.1f to %.1f" % (k, sq(n), *m, 100 * (w * d)[sel].sum() / m[0], m[0] * 26 / sq(n), m[3] * 26 / sq(n)))
w = (K.base * K.bias * K.p * F["Bernardi 2010, all"])[sel]; q = lambda x: np.interp([.16, .5, .84], np.cumsum(w[np.argsort(x)]) / w.sum(), np.sort(x)); print("sigma", q(s[sel]).round(0), "lens redshift", q(K.zl[sel]).round(2), "Einstein radius in kpc", q(K.te[sel] / 206.265 * K.C.angular_diameter_distance(np.linspace(.01, 6, 600)).value[np.clip((K.zl[sel] / .01).astype(int), 0, 599)]).round(2)); print("visible discs, tau 0.5, 1, 3.8:", [round(float((w * vis(t)[sel]).sum() / w.sum()), 2) for t in (.5, 1, 3.8)])
