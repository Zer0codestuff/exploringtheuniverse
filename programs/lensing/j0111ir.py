"""J0111+1713 in F160W: share and place of B, host light, neighbour."""
import sys, glob; sys.path.insert(0, "programs/lensing"); import numpy as np, irfit as I; from astropy.io import fits
F = [f for f in sorted(glob.glob(I.H + "j0111/*flt.fits")) if fits.getheader(f).get("FILTER") == "F160W"]; print(len(F), "frames"); s = I.Fit(F, 17.8100636, 17.2246070, 28)
for nm, kw in (("one point", dict(host=False)), ("one point + host", dict(host=True)), ("two points", dict(host=False, pts=[(-.214, -.036)])), ("two points + round host", dict(host=True, pts=[(-.214, -.036)])), ("two points + free galaxy at A", dict(host=False, pts=[(-.214, -.036)], gal=[(.05, .05)])), ("two points + free galaxy + neighbour", dict(host=False, pts=[(-.214, -.036)], gal=[(.05, .05), (.9, 1.9)]))):
    t = s.run(pe=.02, **kw)
    if nm == "one point": s.dx = s.X[:2 * s.n].reshape(-1, 2)
    print(nm, "chi2", round(t.chi), t.dof, end=" "); i = 2 * t.n + (1 if t.host else 0)
    for j in range(t.ng): p = t.X[i:i + 6]; q = t.Ji @ p[:2]; print("| galaxy E %.2f N %.2f re %.2f n %.1f flux/A %.3f" % (*q, np.exp(p[2]) * .128, np.exp(p[3]), t.F[1 + t.host + j] / t.F[0]), end=" "); i += 6
    for j in range(t.npt): q = t.Ji @ t.X[i:i + 2]; k = 1 + t.host + t.ng + j; print("| B E %.3f N %.3f +- %.3f flux/A %.3f +- %.3f" % (*q, t.eX[i] * .128, t.F[k] / t.F[0], t.eF[k] / t.F[0]), end=" "); i += 2
    if t.host: print("| host/A %.3f re %.2f" % (t.F[1] / t.F[0], np.exp(t.X[2 * t.n]) * .128), end="")
    print(flush=True)
