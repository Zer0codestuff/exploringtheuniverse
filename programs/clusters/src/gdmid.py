"""Round 9b: who makes the middle third warm along the line of sight? weights from place and both motions only."""
import sys, numpy as np; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F
m = F.stars(); D = F.data(m); D["bin"] = np.zeros(len(m), int); S = F.run(D, 1, 12000); t = np.median(S, 0); N = dict(D, v=D["v"] * 0, ev=D["ev"] * 0 + 1e3); pt, pc = F.lnL(t, N, each=True); c = np.hypot(1e3, 0) * 2.50663 / (2 * F.W["v"]); Z = (1 - pt - pc) + c * (pt + pc); pt = c * pt / Z; T = t[10:22].reshape(4, 3); x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); v = D["v"] - T[1] @ P; u = D["u"] - T[3] @ P; e = np.hypot(m.V_ERR.values, 1.36); w = pt > .7
for a in range(-60, 0, 5):
    k = w & (m.phi1.values >= a) & (m.phi1.values < a + 5) & (np.abs(v) < 12); W = 1 / (e[k]**2 + 1.5**2); mu = (W * v[k]).sum() / W.sum(); U = 1 / (D["eu"][k]**2 + .9**2); mu2 = (U * u[k]).sum() / U.sum()
    print("%4d n %2d | mean V %+.2f +- %.2f, chi2/n (no spread) %.2f, > 3 sigma %d | mean across %+.2f +- %.2f, chi2/n %.2f" % (a, k.sum(), mu, W.sum()**-.5, np.mean(((v[k] - mu) / e[k])**2), (np.abs(v[k] / e[k]) > 3).sum(), mu2, U.sum()**-.5, np.mean(((u[k] - mu2) / D["eu"][k])**2)))
k = w & (m.phi1.values >= -40) & (m.phi1.values < -20); i = np.where(k)[0]; i = i[np.argsort(-np.abs(v[i] / e[i]))][:10]
for j in i: print("phi1 %.1f V %+.1f +- %.1f  across %+.1f +- %.1f along %+.1f  dphi2 %+.2f [Fe/H] %.2f G %.1f pt %.2f" % (m.phi1.values[j], v[j], e[j], u[j], D["eu"][j], D["a"][j], D["p"][j], m.FEH.values[j], m.g.values[j], pt[j]))
