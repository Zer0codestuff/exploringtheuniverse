"""Quick forecast: a dark point mass M drifting in front of many Gaia stars bends their proper motions by d(thetaE^2 b/|b|^2)/dt. Expected S/N^2 = sum over background stars of (thetaE^2 mu / b^2)^2 / sig^2, b > bmin.
Limit on f = 3 / (number of lenses with S/N > 8 if all halo dark matter were such objects). Local density 0.0104 suns/pc3, NFW-like in distance ignored (constant to 4 kpc)."""
import numpy as np; RHO = .0104
F = [("bulge fields", 100, 1.0, .35, 6), ("inner disc", 800, .15, .30, 4), ("rest of the disc", 5000, .02, .25, 3)]      # square degrees, stars per arcsec2 with G < 20 and pm error, mas/yr, usable lens distance kpc
for lM in np.arange(2, 7.1, .5):
    M = 10 ** lM; N = 0
    for n, A, s, e, dm in F:
        D = np.linspace(.1, dm, 60); tE2 = 4 * 4.30091e-3 * M / 299792.458 ** 2 / (D * 1e3) * (1 - D / 8) * (206264806) ** 2; mu = 250 / 4.74 / D      # mas^2, mas/yr
        bmin = np.maximum(500, np.sqrt(1 / (np.pi * s)) * 1000); sn2 = np.pi * s / 1e6 * (tE2 * mu) ** 2 / e ** 2 / bmin ** 2      # integral of b^-4 2 pi b db = pi / bmin^2
        N += np.trapezoid((sn2 > 64) * A * (np.pi / 180) ** 2 * (D * 1e3) ** 2 * RHO / M, D * 1e3)
    print("10^%.1f suns: lenses seen if f = 1: %.2g -> f < %.1e" % (lM, N, 3 / N if N else np.inf))
