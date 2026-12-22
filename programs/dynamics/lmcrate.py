"""Ejection rates of the disc runaways per speed class, and the count of Milky Way disc runaways that the HVS Survey would see if its disc ejected stars like the LMC, scaled by star formation rate. Also the pull of slow stars into fast bins by motion errors and distance."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcnew as X, lmcsim as L
s = L.Sim(); f = X.Fit(s); w, l, T = f.fit(); g = np.random.default_rng(1); vis = f.D.sum(1) / f.n; rate = w[:5] / X.EFF / vis / s.T; B = np.array([(lambda b: f.fit(b, n=900)[0][:5])(g.poisson(f.h.ravel()).astype(float)) for _ in range(80)]) / X.EFF / vis / s.T
m0 = (2.5**-1.3 - 4.2**-1.3) / (2**-1.3 - 12**-1.3); print("share of ejected stars that is alive and in the test area", vis.round(4)); print("ejections per Myr, 2 to 12 Msun, by class", X.CL, rate.round(3), "68%", np.percentile(B, [16, 84], axis=0).round(3).tolist(), "| share with 2.5 to 4.2 Msun %.2f" % m0)
n = 3000000; mw = []; keep = []
for c in X.CL: _, sv = X.run(s, "mw", *c, n, g); mw.append(len(sv) / n * s.T); keep.append(sv)
mw = np.array(mw); print("Milky Way disc stars in the HVS Survey per unit rate", mw.round(4))
for r, t in ((10, "Han et al.: 1.9 against 0.2 Msun/yr"), (5, "2.0 against 0.4"), (3.3, "1.65 against 0.5")): e = (B * mw).sum(1) * r; print("SFR ratio %.1f (%s): expected Milky Way runaways %.1f (68%% %.1f to %.1f)" % (r, t, (rate * mw).sum() * r, *np.percentile(e, [16, 84])), "by class", (rate * mw * r).round(2))
print("LMC runaways in the survey", (w[:5] * f.ns / f.D.sum(1) / X.EFF).round(2))
print("true ejection speed of the model stars seen outward (phi < 20) at v above 300, 400:")
for v0 in (300, 400): z = np.array([((lambda d: ((d.v > v0) & (np.abs(d.phi) < 20)).sum())(X.inside(f.near[c]))) for c in X.CL]) * w[:5] / f.D.sum(1); print("  v >", v0, (z / z.sum()).round(3))
z = X.inside(f.near[(100, 200)]); z2 = X.inside(f.near[(200, 300)]); d = z2.copy(); d["ml"], d["mb"] = d.ml0, d.mb0; d = X.obs(d); print("share of the 200-300 class seen above 300 km/s: with errors %.3f, without %.3f; 100-200: %.4f" % ((z2.v > 300).mean(), (d.v > 300).mean(), (z.v > 300).mean()))
