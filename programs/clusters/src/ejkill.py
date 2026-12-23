"""Round 7: attack on the chance rate (distance, metallicity of the sample), (b) giants and tight binaries, (c) ejection rate, and the velocity and distance J0731+3717 must have if it left the centre of M15."""
import sys, glob, os, re, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
from scipy.optimize import minimize
D = "data/clusters/r7/"; f = pd.read_parquet(D + "fast.parquet"); f = f[(f.vgsr > 400) & (f.radial_velocity_error < 3) & (4.7405 * np.hypot(f.pmra, f.pmdec) / f.plx > 100)]; m = pd.read_parquet(D + "fast_feh.parquet").drop_duplicates("source_id").set_index("source_id"); f["fe"] = f.source_id.map(m.mh_gspspec_calib.fillna(m.mh_gspphot))
L = open("data/clusters/mwgc.dat").read().split("\n"); i = [k for k, l in enumerate(L) if "[Fe/H]" in l][0]; H = {}; norm = lambda s: re.sub(r"[^A-Z0-9]", "", s.upper().replace("TERZAN", "TER").replace("PALOMAR", "PAL"))
for l in L[i + 1:]:
    if "c        r_c" in l or "v_r" in l: break
    try: H[norm(l[:11])] = float(l[12:19])
    except ValueError: pass
r = pd.concat([pd.read_parquet(q) for q in glob.glob(D + "pairs_past_400_gala_*_*.parquet")]); r = r[~((r.rot == 0) & (r.mir == 0))]; r["fs"] = r.source_id.map(f.set_index("source_id").fe); r["fc"] = r.cluster.map(lambda c: H.get(norm(c))); r["ok"] = (r.fs - r.fc).abs() < .2; ns = 13
def rate(a, b, lab): print("%-26s stars %5d  chance pairs per 943: %.1f +- %.1f, with metallicity match %.2f +- %.2f" % (lab, len(a), len(b) / ns / len(a) * 943, len(b)**.5 / ns / len(a) * 943, b.ok.sum() / ns / len(a) * 943, max(b.ok.sum(), 1)**.5 / ns / len(a) * 943))
rate(f, r, "all"); [rate(f[f.plx.between(1 / b, 1 / a)], r[r.plx.between(1 / b, 1 / a)], f"distance {a}-{b} kpc") for a, b in ((.01, 2), (2, 3), (3, 4), (4, 5))]; [rate(f[f.fe.between(a, b)], r[r.fs.between(a, b)], f"[M/H] {a} to {b}") for a, b in ((-5, -2), (-2, -1.5), (-1.5, -1), (-1, 1))]; [rate(f[f.vgsr.between(a, b)], r[r.vgsr.between(a, b)], f"V {a}-{b}") for a, b in ((400, 420), (420, 460), (460, 2000))]
print("distances of the sample 16/50/84", np.percentile(1 / f.plx, [16, 50, 84]).round(2))
# (b)
print("(b) giants"); Rs = 1 / 215.03
for n, G, c, mu, v in (("A", 14.384, 1.148, 15.25, 816.), ("B", 13.148, 1.533, 15.16, 431.), ("2P", 12.455, 1.467, 15.30, 437.)):
    AG_ = .1; c0 = c - .05; T = 8489.8 - 4643.8 * c0 + 1262.0 * c0**2 - 110 * c0**3 * 0; T = 5040 / (.5323 + .4775 * c0 - .0344 * c0**2 - .0110 * -1.6 * c0 * 0 - .0020 * 0); BC = -.25 if T > 4800 else -.55; Lum = 10**(-.4 * (G - mu - AG_ + BC - 4.74)); R = np.sqrt(Lum) / (T / 5772)**2
    for q, frac in (("equal masses", .38),):
        a = R * Rs / frac; vm = lambda M: 460 * (a / .1)**-.5 * (1.6 / 2)**(1 / 3) * (M / 1e3)**(1 / 6); print(n, "Teff %.0f R %.0f Rsun = %.2f AU, tightest binary %.2f AU, highest speed at 1e3 / 1e4 / 5e4 Msun: %.0f %.0f %.0f km/s" % (T, R, R * Rs, a, vm(1e3), vm(1e4), vm(5e4)), "mass needed %.1e" % (1e3 * (v / vm(1e3))**6), "Msun (M2 has 6.2e5)")
# (c)
g = pd.read_parquet(D + "M2_in.parquet"); R = np.hypot(g.ra - 323.36258, g.dec + .82325) * 60; s = np.hypot(.2, np.hypot(g.pmra_error, g.pmdec_error)); k = g[(np.hypot(g.pmra - 3.473, g.pmdec + 2.166) < 3 * s) & (R < 12)]
for lim, nm in ((14.5, "A+B"), (13.3, "B")): x = (k.phot_g_mean_mag < lim).sum(); print("(c) M2 members in Gaia with G <", lim, x)
# prediction
a = pd.read_parquet(D + "claims_gs.parquet").set_index("source_id").loc[898707303799931392]
def miss(p, pm=(a.pmra, a.pmdec), c=(10.71, -.628, -3.809, -106.84), mod="gala", full=False):
    st = O.cart(a.ra, a.dec, np.array([p[0]]), pm[0], pm[1], p[1], "new"); cl = O.cart(322.49304, 12.167, np.array([c[0]]), c[1], c[2], c[3], "new"); t, A = O.run(st, -26, .05, mod); _, C = O.run(cl, -26, .05, mod); q = O.closest(A, C, t); return q if full else q[0][0]
rng = np.random.default_rng(8); P = []
for j in range(60):
    z = rng.standard_normal(6) * (j > 0); w = minimize(miss, (1.3, 197.), args=((a.pmra + a.pmra_error * z[0], a.pmdec + a.pmdec_error * z[1]), (10.71 + .1 * z[2], -.628 + .02 * z[3], -3.809 + .02 * z[4], -106.84)), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=.05, maxiter=150)); P.append((*w.x, w.fun))
P = np.array(P); print("J0731 from the centre of M15 needs distance %.4f +- %.4f kpc and velocity %.1f +- %.1f km/s; smallest miss %.1f pc (nominal), 16/50/84 %s" % (P[0, 0], P[1:, 0].std(), P[0, 1], P[1:, 1].std(), P[0, 2], np.percentile(P[1:, 2], [16, 50, 84]).round(1)), "correlation", np.corrcoef(P[1:, 0], P[1:, 1])[0, 1].round(2)); np.save(D + "need.npy", P)
