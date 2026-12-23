"""Re-derives the numbers of this node from public archives (about 12 minutes on one core; needs numpy, scipy, pandas, astropy, requests, matplotlib).
Downloads: Gaia DR4 epoch images (DataLink), one DESI DR1 spectrum, two CFHT exposures (CADC), one Legacy Surveys DR9 cutout, Gaia star positions, spectral templates.
Options: mc = also sample the lens model (4 more minutes)."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import numpy as np, pandas as pd, warnings; warnings.simplefilter("ignore"); np.set_printoptions(precision=3, suppress=True)
SID, RA, DE, ZQ = 1375260416649354240, 232.194744, 36.630981, 2.413; BAD = []
def check(name, value, ref, tol):
    ok = abs(value - ref) <= tol; BAD.extend([] if ok else [name]); print(f"   {'ok ' if ok else 'NOT'} {name}: {value:.4g} (node: {ref:.4g}, tolerance {tol:.2g})", flush=True)
print("1. GAIA DR4 EPOCH IMAGES: one point or two?")
import gaia_images as G
q = G.Src(G.read(SID), G.T); r = q.fit(q.th); print(f"   quasar: two points instead of one lower chi2 by {r['pair']:.0f}; separation {r['sep']:.1f} mas, direction {r['pa']:.1f} deg, share of the fainter {r['f']:.2f}, {q.nt} visits"); check("chi2 gain of two points", r["pair"], 4888, 500)
for s in (1169654186092361600, 6543319384818017920, 3661328743596662400, 3782887072671831424, 2608646621717857664):
    c = G.Src(G.read(s), G.T); z = c.fit(c.th); print(f"   ordinary quasar {s}: chi2 gain {z['pair']:.0f}"); BAD += ["control"] if z["pair"] > 200 else []
a = np.radians(r["pa"]); o, S = G.report(SID, r["sep"] * np.sin(a), r["sep"] * np.cos(a), r["f"]); L = S.lc; k = np.corrcoef(np.log(L.F1), np.log(L.F2))[0, 1]
check("separation of A and B (mas)", o["sep"], 80.9, .6); check("direction (deg)", o["pa"], 209.5, .8); check("flux ratio B/A", np.median(L.F2 / L.F1), .915, .03); check("relative motion, mas/yr east", o["dpmE"], -.73, .3); check("relative motion, mas/yr north", o["dpmN"], .84, .3)
print(f"   A varies by {o['rmsA']:.2f}, B by {o['rmsB']:.2f} (rms), the ratio by {o['rmsR']:.3f}"); check("correlation of A and B", k, .89, .04); check("chi2 of a constant ratio", o["chiR"], 1.41, .2)
print("2. DESI DR1 SPECTRUM of the red galaxy, quasar removed")
import spectrum as D
d, _ = D.spectrum("main", "dark", 9771, 39633015885793921); tpl = D.load(); c0, n, M = D.scan(d, ZQ, tpl); b = D.best(M); print(f"   {n} pixels; best galaxy redshift {b[0]:.4f} (chi2 gain {b[1]:.0f}), best other redshift {b[2]:.4f} ({b[3]:.0f})"); check("redshift of the galaxy", b[0], .484, .001); check("chi2 gain", b[1], 308, 40); check("chi2 gain of the next redshift", b[3], 72, 25)
print("3. CFHT r IMAGES OF JULY 2017: images 3 and 4")
import ground_images as C
pair = (o["sep"] / 1000 * np.sin(np.radians(o["pa"])), o["sep"] / 1000 * np.cos(np.radians(o["pa"])), .48); F = C.setup(RA, DE, [C.cadc("2159332p", RA, DE), C.cadc("2159191p", RA, DE)]); off = list(np.concatenate([f.dast for f in F])); g0 = [-.95, .4, np.log(.3), .8, 100, 3]
f1 = C.fit(F, 0, pair, off, False); f2 = C.fit(F, 0, pair, [*f1["x"], *g0]); f3 = min((C.fit(F, 1, pair, [*f1["x"], *g0, *p]) for p in ((-1.45, -.45), (-1.05, 1.25))), key=lambda v: v["chi2"]); f4 = min((C.fit(F, 2, pair, [*f1["x"], *g0[:2], np.log(e), .8, 100, m, -1.45, -.45, -1.05, 1.25]) for e, m in ((.3, 3), (.8, 4))), key=lambda v: v["chi2"])
print(f"   chi2 for {f1['n']} pixels: quasar {f1['chi2']:.0f}, + galaxy {f2['chi2']:.0f}, + one point {f3['chi2']:.0f}, + two points {f4['chi2']:.0f}"); X = f4["x"][4:]; m = np.mean([v["mag"] for v in f4["out"]], 0)
check("chi2 with two points", f4["chi2"], 2381, 60)
for nm, v, w, t in (("galaxy E", X[0], -.821, .02), ("galaxy N", X[1], .382, .02), ("image 3 E", X[6], -1.387, .03), ("image 3 N", X[7], -.420, .03), ("image 4 E", X[8], -1.109, .05), ("image 4 N", X[9], 1.150, .05), ("r of the pair", m[0], 19.56, .05), ("r of the galaxy", m[1], 20.23, .08), ("r of image 3", m[2], 23.04, .1), ("r of image 4", m[3], 23.6, .15)): check(nm, v, w, t)
print("4. THE SAME POSITIONS IN THE LEGACY SURVEYS r IMAGE OF 2016")
Lf = C.setup(RA, DE, [C.legacy(RA, DE)])[0]; p = C.least_squares(lambda u: C.solve([Lf], [*u, *X], 2, pair), [0, 0], x_scale=.03); _, w = C.solve([Lf], [*p.x, *X], 2, pair, True, True); ml = w[0]["mag"]; zero = -.07; dm = m - (ml - zero); print("   mag fainter in 2017 than in 2016 (field stars: zero points differ by -0.07): pair, galaxy, image 3, image 4 =", dm)
check("fading of the pair", dm[0], .65, .06); check("fading of the galaxy", dm[1], .06, .1); check("fading of image 3", dm[2], .72, .12); check("fading of image 4", dm[3], .63, .2)
yr = L.t + 2017.5 if L.t.abs().max() < 10 else L.t; T = L.F1 + L.F2; e1, e2 = T[(yr > 2015.9) & (yr < 2016.5)].median(), T[(yr > 2017.2) & (yr < 2017.8)].median(); print(f"   Gaia, pair, same months: {2.5 * np.log10(e1 / e2):.2f} mag fainter in 2017")
print("5. LENS MODEL on the four positions")
import lens as Z
from scipy.optimize import minimize
rng = np.random.default_rng(0); best = None
for _ in range(16):
    z = np.array([.93, .87, .65, .03, -.08, -.821, .382, 1.]) + rng.normal(0, 1, 8) * [.03, .05, .6, .04, .04, .005, .005, .0]; fun = lambda v: -max(Z.lnp([*v, 1.], False), -1e9); s = minimize(fun, z[:7], method="Nelder-Mead", options=dict(maxiter=8000, maxfev=8000, xatol=1e-7, fatol=1e-5, adaptive=True)); s = minimize(fun, s.x, method="Nelder-Mead", options=dict(maxiter=8000, maxfev=8000, xatol=1e-7, fatol=1e-5, adaptive=True)); best = s if best is None or s.fun < best.fun else best
ll, c2, mu, ra, src = Z.lnp([*best.x, 1.], False, True); th = best.x[0] / best.x[1] ** .5; print(f"   isothermal ellipsoid + shear: chi2 of the positions {c2:.2f}, axis ratio {best.x[1]:.2f}, shear {np.hypot(*best.x[3:5]):.3f}, magnifications {mu}"); from astropy.cosmology import FlatLambdaCDM; cc = FlatLambdaCDM(70, .3); sig = 299792.458 * np.sqrt(th / 206264.8 / 4 / np.pi * (cc.angular_diameter_distance(ZQ) / cc.angular_diameter_distance_z1z2(.4838, ZQ)).value)
check("chi2 of the positions", c2, .5, 1.5); check("Einstein radius (arcsec)", th, .905, .02); check("velocity dispersion (km/s)", sig, 215, 4); check("predicted flux of image 3 / pair", ra[0], .034, .008); check("predicted flux of image 4 / pair", ra[1], .019, .006); print("   measured flux / pair:", 10 ** (-.4 * (m[2:4] - m[0])))
if "mc" in sys.argv:
    O, acc, B = Z.sample(False); f = [Z.lnp(p, False, True) for p in O]; mm = np.array([np.abs(x[2]) for x in f]); print("   sampled, free slope: total magnification 2.5 16 50 84 97.5%:", np.percentile(mm.sum(1), [2.5, 16, 50, 84, 97.5]))
print("ALL CHECKS PASSED" if not BAD else f"FAILED: {BAD}"); sys.exit(bool(BAD))
