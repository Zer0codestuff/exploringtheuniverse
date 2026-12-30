"""Pilot round 12: bias of the motion distance when orbits are radial outside ra. Plummer (half-light radius 1), Osipkov-Merritt, projected at the radii of the stars used."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, "programs/clusters/src"); import kdist as K
a = 1.; R = []; 
for n, g in K.s.groupby("cluster"):
    e0 = g.sig0.iloc[0] / 4.74047 / g.D.iloc[0]; g = g[(np.maximum(g.pmra_error, g.pmdec_error) < e0 / 3) & (np.abs(g.drv) < 3.5 * np.hypot(g.sig0, 2) + 5)]
    if len(g) >= 60: R.append(g.rrh.values)
R = np.clip(np.concatenate(R), .02, 5.5); Rg = np.geomspace(.02, 5.5, 60); r = np.geomspace(.005, 400, 6000); rho = (1 + r * r)**-2.5; M = r**3 * (1 + r * r)**-1.5
def model(ra):
    q = (1 + r * r / ra**2) if np.isfinite(ra) else np.ones_like(r); f = q * rho * M / r**2; I = np.concatenate([np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(r))[::-1])[::-1], [0]]); s2 = I / (q * rho); b = 1 - 1 / q; o = []
    for x in Rg:
        z = np.geomspace(1e-3, 300, 1500); rr = np.sqrt(z * z + x * x); w = np.interp(rr, r, rho); S = np.interp(rr, r, s2); B = np.interp(rr, r, b); c = x * x / rr**2; W = np.trapezoid(w, z); o.append([np.trapezoid(w * S * y, z) / W for y in (1 - B * c, 1 - B * (1 - c), 1 - B)])     # along the sight, towards the centre on the sky, around it
    l, R_, T = [np.interp(np.log(R), np.log(Rg), y) for y in np.array(o).T]; return .5 * np.log(l.mean() / ((R_ + T).mean() / 2)), np.sqrt(R_.mean() / T.mean())
A = [(ra, *model(ra)) for ra in (np.inf, 20, 10, 7, 5, 4, 3, 2.5, 2, 1.5)]
for x in A: print("ra %5.1f: bias of ln D %+.3f, in-out over around %.3f" % x)
rt, bi = np.array(A)[:, 2], np.array(A)[:, 1]; b = np.interp([1.037, 1.053, 1.069], rt, bi); print("measured 1.053 +- 0.016 -> bias %+.3f (%+.3f to %+.3f); left over: %+.3f +- %.3f" % (b[1], b[0], b[2], -.052 - b[1], np.hypot(.0145, (b[0] - b[2]) / 2)))
