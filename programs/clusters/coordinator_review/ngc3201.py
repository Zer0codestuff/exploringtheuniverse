"""Independent check of the NGC 3201 dispersion profile and dark mass limit: own selection, own mixture likelihood, simple isotropic Jeans model.
Input: the star table that the clean check downloaded from the public bulk files."""
import sys, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore")
from scipy.optimize import minimize
from scipy.interpolate import interp1d
d = pd.read_csv(sys.argv[1]); Gm = float(sys.argv[2]) if len(sys.argv) > 2 else 17.8
ra0, de0, D = 154.40343, -46.41248, 4.74                                   # Harris centre, Baumgardt & Vasiliev distance [kpc]
rv = 493.65                                                                 # km/s
k = 4.74047 * D
a, b, a0, b0 = map(np.radians, (d.ra, d.dec, ra0, de0))
x = np.cos(b) * np.sin(a - a0); y = np.sin(b) * np.cos(b0) - np.cos(b) * np.sin(b0) * np.cos(a - a0)
th = np.arcsin(np.hypot(x, y)); d["R"] = th * D * 1e3; ph = np.arctan2(x, y)
d = d[(d.phot_g_mean_mag < Gm) & (d.phot_g_mean_mag > 11.5) & (d.ruwe < 1.25) & (d.ipd_frac_multi_peak <= 3)].copy()
ph = ph[d.index]; x, y = x[d.index], y[d.index]
# systemic motion from the inner stars, by iterated clipping
c = d[(d.R > 5) & (d.R < 15)]; m = np.array([8.35, -1.98])
for _ in range(8): s = c[np.hypot(c.pmra - m[0], c.pmdec - m[1]) < .5]; m = np.array([s.pmra.mean(), s.pmdec.mean()])
# perspective contraction from the line-of-sight velocity: pm_r = -v_los * theta / D
u = (d.pmra - m[0]) * k + rv * x; v = (d.pmdec - m[1]) * k + rv * y
d["vR"] = u * np.sin(ph) + v * np.cos(ph); d["vT"] = u * np.cos(ph) - v * np.sin(ph)
f = 1.10; d["eR"] = d.eT = 0.; d["eR"] = f * k * np.sqrt((np.sin(ph) * d.pmra_error) ** 2 + (np.cos(ph) * d.pmdec_error) ** 2); d["eT"] = f * k * np.sqrt((np.cos(ph) * d.pmra_error) ** 2 + (np.sin(ph) * d.pmdec_error) ** 2)
d = d[((d.parallax - 1 / D + .02) / np.hypot(d.parallax_error, .02)).abs() < 3]
# colour cut: running median ridge of clean inner members, half width 0.06 mag + spread
i = d[(d.R < 15) & (np.hypot(d.vR, d.vT) < 10)].sort_values("phot_g_mean_mag"); g = np.arange(11.75, Gm + .1, .25); md = [i.bp_rp[(i.phot_g_mean_mag - z).abs() < .3].median() for z in g]
d = d[(d.bp_rp - np.interp(d.phot_g_mean_mag, g, md)).abs() < .10]
# depth: line-of-sight spread of a Plummer-like outer profile n ~ r^-3.5 gives sigma_z about 0.75 R
Vt = k * np.hypot(*m)
B = [9, 13, 18, 25, 34, 44, 57, 72]; out = []
print("systemic motion", m.round(3), "transverse speed %.0f km/s" % Vt, "stars", len(d))
for lo, hi in zip(B[:-1], B[1:]):
    s = d[d.R.between(lo, hi) & (np.hypot(d.vR, d.vT) < 14)]; A = np.pi * 14 ** 2
    e2R, e2T = s.eR ** 2, s.eT ** 2
    def nl(p):
        h = 1 / (1 + np.exp(-p[0])); r, t = np.exp(p[1]), np.exp(p[2]); a_, b_ = r * r + e2R, t * t + e2T
        L = (1 - h) * np.exp(-.5 * (s.vR ** 2 / a_ + (s.vT - p[3]) ** 2 / b_)) / (2 * np.pi * np.sqrt(a_ * b_)) + h / A
        return -np.log(L).sum()
    r = min((minimize(nl, [q, np.log(z), np.log(z), 0], method="Nelder-Mead", options=dict(maxiter=8000, xatol=1e-4, fatol=1e-4)) for q in (-4, -1) for z in (1, 3)), key=lambda z: z.fun)
    # common dispersion, error from the likelihood width
    gr = np.linspace(.2, 6, 300); W = np.array([nl([r.x[0], np.log(z), np.log(z), r.x[3]]) for z in gr]); w = np.exp(-(W - W.min())); w /= w.sum(); mu = (w * gr).sum(); sd = np.sqrt((w * (gr - mu) ** 2).sum())
    dep = np.sqrt(.5) * Vt * .75 * s.R.median() / (D * 1e3); cor = np.sqrt(max(mu ** 2 - dep ** 2, 0)); out.append((s.R.median(), mu, sd, cor, len(s), 1 / (1 + np.exp(-r.x[0]))))
    print("R %5.1f  N %4d field %.2f  sigma %.2f +- %.2f  after depth %.2f   (radial %.2f tangential %.2f rotation %.2f)" % (s.R.median(), len(s), out[-1][-1], mu, sd, cor, np.exp(r.x[1]), np.exp(r.x[2]), r.x[3]))
o = np.array(out)
# isotropic Jeans: tracer n ~ (1+r^2/a^2)^(-g/2) truncated at 85 pc, stars follow the tracer, dark mass ~ r^2
rg = np.geomspace(.05, 85, 600); Gn = 4.30091e-3
i = d[(np.hypot(d.vR, d.vT) < 6)]; bb = np.geomspace(5, 60, 14); n = np.histogram(i.R, bb)[0]; ar = np.pi * np.diff(bb ** 2); Rm = np.sqrt(bb[1:] * bb[:-1]); bg = (np.hypot(d.vR, d.vT).between(8, 14) & (d.R > 60)).sum() / (np.pi * (14 ** 2 - 8 ** 2)) * np.pi * 36 / (np.pi * (d.R.max() ** 2 - 60 ** 2))
def dens(p, r): return (1 + (r / np.exp(p[0])) ** 2) ** (-p[1] / 2) * np.clip(1 - (r / 88) ** 2, 0, 1)
def proj(fn, R):
    z = np.linspace(0, 1, 400) ** 2 * 85; r = np.sqrt(R[:, None] ** 2 + z ** 2); return 2 * np.trapezoid(np.interp(r, rg, fn, right=0), z, axis=1)
def nd(p): mu = np.exp(p[2]) * proj(dens(p, rg), Rm) * ar + bg * ar; return (mu - n * np.log(mu)).sum()
p = minimize(nd, [np.log(5), 3.5, 0], method="Nelder-Mead", options=dict(maxiter=6000)).x; nu = dens(p, rg) + 1e-30
cum = np.r_[0, np.cumsum(.5 * (nu[1:] * rg[1:] ** 2 + nu[:-1] * rg[:-1] ** 2) * np.diff(rg))]; cum /= cum[-1]
def sig(Ms, Md, st):
    Me = Ms * np.interp(rg / st, rg, cum) + Md * (rg / 50) ** 2; ig = nu * Gn * Me / rg ** 2; c = np.r_[0, np.cumsum(.5 * (ig[1:] + ig[:-1]) * np.diff(rg))]; s2 = (c[-1] - c); return proj(s2, o[:, 0]) / proj(nu, o[:, 0])
def chi(q): m2 = sig(np.exp(q[0]), q[1] * 1e3, np.exp(q[2])); return (((np.sqrt(np.clip(m2, 1e-6, None)) - o[:, 3]) / o[:, 2]) ** 2).sum() + (q[2] / .15) ** 2
f0 = minimize(lambda q: chi([q[0], 0, q[1]]), [np.log(1.6e5), 0], method="Nelder-Mead"); G = np.arange(-60, 401, 10.); P = [minimize(lambda q: chi([q[0], z, q[1]]), f0.x, method="Nelder-Mead").fun for z in G]; P = np.array(P); w = np.exp(-.5 * (P - P.min())); w /= w.sum()
mu, sd = (w * G).sum(), np.sqrt((w * (G - mu) ** 2).sum())
print("tracer slope %.2f scale %.1f pc | stars alone %.3g Msun chi2 %.1f for %d bins | dark mass inside 50 pc %.0f +- %.0f thousand (formal), 95%% limit with errors x 1.46: %.0f" % (p[1], np.exp(p[0]), np.exp(f0.x[0]), f0.fun, len(o), mu, sd, max(mu, 0) + 1.645 * 1.46 * sd))
for z in (155, 445): print("  dark mass %d thousand: chi2 worse than the best by %.1f (formal), %.1f with enlarged errors" % (z, np.interp(z, G, P) - P.min() if z < 400 else np.nan, (np.interp(z, G, P) - P.min()) / 1.46 ** 2 if z < 400 else np.nan))
