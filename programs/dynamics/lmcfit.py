"""Black hole stars near the LMC: prediction from the HVS Survey (9.5 LMC stars) against counts, and a binned fit of all templates with the mirror field as background."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcmodel as M
from scipy.optimize import minimize; from scipy.stats import poisson, gamma
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); r = np.radians
import astropy.units as u; from astropy.coordinates import SkyCoord
c = SkyCoord(l=q.gl.values * u.deg, b=q.gb.values * u.deg, frame="galactic").icrs; q["ra"], q["dec"] = c.ra.deg, c.dec.deg          # mirror stars at their reflected places
q["pa"] = np.degrees(np.arctan2(np.sin(r(q.ra - 81.28)) * np.cos(r(q.dec)), np.cos(r(-69.78)) * np.sin(r(q.dec)) - np.sin(r(-69.78)) * np.cos(r(q.dec)) * np.cos(r(q.ra - 81.28)))) % 360; q["ds"] = np.degrees(np.arccos(np.clip(np.sin(r(q.dec)) * np.sin(r(-72.8)) + np.cos(r(q.dec)) * np.cos(r(-72.8)) * np.cos(r(q.ra - 13.2)), -1, 1)))
EFF = .92; cut = lambda d: d[d.th.between(5, 30) & (d.ds > 7) & (d.v > 240) & (d.v < 2000)]
L, B = cut(q[q.field == "lmc"]), cut(q[q.field == "mir"]); print("stars in the test area:", len(L), "mirror", len(B))
print("| origin | speeds | HVS Survey stars simulated | predicted, all in area | predicted > 600 km/s within 15 deg of radial | found | mirror |"); H = {}
reg = lambda d: d[(d.v > 600) & (np.abs(d.phi) < 15)]; o, b = len(reg(L)), len(reg(B))
for nm, law in (("500 to 1200, equal per log", (500, 1200, -1)), ("steep v^-3, 400 to 1500", (400, 1500, -3)), ("steep v^-5, 400 to 1500", (400, 1500, -5)), ("flat 700 to 1500", (700, 1500, 0))):
    d = cut(M.run("hvs", 250000, law)); w = 9.5 / M.NSV * EFF; H[nm] = (d, w); print("| black hole | %s | %d | %.0f | %.1f | %d | %d |" % (nm, M.NSV, len(d) * w, len(reg(d)) * w, o, b), flush=True)
    for lim in (np.linspace(0, 60, 6001),): post = np.array([np.trapezoid(poisson.pmf(o, s + (y := np.linspace(.05, 40, 800))) * gamma.pdf(y, b + 1), y) for s in lim[::20]]); cu = np.cumsum(post) / post.sum(); up = lim[::20][np.searchsorted(cu, .95)]
    print("    limit (95%%) %.1f stars in the fast radial region = %.2f of the prediction" % (up, up / (len(reg(d)) * w)))
T = {k: cut(M.run(k)) for k in ("disc", "smc")}
E = [[5, 10, 17, 30], [240, 400, 600, 1000, 2000], [0, 8, 20, 60, 180], [0, 60, 210, 290, 360]]; hist = lambda d: np.histogramdd(np.c_[d.th, d.v, np.abs(d.phi), d.pa], E)[0].ravel()
hL, hB = hist(L), hist(B); bgm = hB.reshape(3, 4, 4, 4).sum(3); sh = None
def smooth(h): x = h.reshape(3, 4, 4, 4); z = x + .25 * x.sum(3, keepdims=True) / x.sum(3, keepdims=True).clip(1) ; return z.ravel()
bk = smooth(hB)
for nm, (d, w) in H.items():
    t = [hist(d), hist(T["disc"]), hist(T["smc"])]; t = [x / x.sum() for x in t]
    def nll(p, h, fix=None): p = np.exp(p); s = (p[0] if fix is None else fix) * t[0] + p[1] * t[1] + p[2] * t[2] + p[3] * bk; return (s - h * np.log(s + 1e-9)).sum()
    f = minimize(nll, np.log([10, 30, 30, 1]), (hL,), method="Nelder-Mead", options=dict(maxiter=6000, maxfev=6000)); pr = len(d) * w; g = minimize(nll, f.x, (hL, pr), method="Nelder-Mead", options=dict(maxiter=6000, maxfev=6000)); up = [x for x in np.arange(0, 80, 1.) if 2 * (minimize(nll, f.x, (hL, x), method="Nelder-Mead", options=dict(maxiter=3000)).fun - f.fun) < 2.71]
    print("fit, %s: black hole %.1f (95%% < %.0f), disc runaways %.0f, SMC %.0f, background %.2f; predicted black hole stars %.0f, delta chi2 against best %.1f" % (nm, *np.exp(f.x[:1]), max(up), *np.exp(f.x[1:]), pr, 2 * (g.fun - f.fun)), flush=True)
