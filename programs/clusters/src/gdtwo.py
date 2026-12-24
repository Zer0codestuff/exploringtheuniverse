"""Round 9b: the statistic of Carlberg+ 2026 (two Gaussians on ONE velocity, no place used), error-corrected, along the line of sight and across the stream, same stars; plus the share of field stars without using velocity"""
import sys, numpy as np; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F
m = F.stars(); D = F.data(m); D["bin"] = np.zeros(len(m), int); S = F.run(D, 1, 12000); t = np.median(S, 0); x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); T = t[10:22].reshape(4, 3)
k = (m.V_ERR < 5).values & m.FEH.between(-3, -1.8).values & (np.abs(D["v"]) < 30) & (np.abs(D["p"]) < 6) & (np.abs(D["a"]) < 40); print("stars", k.sum())
for q, o in (("v", 1e4), ("u", 1e4)):
    r = dict(D); j = {"v": 1, "u": 3}[q]; r[q] = T[j] @ P; r["e" + q] = D["e" + q] * 0 + o; pt, pc = F.lnL(t, r, each=True); c = o * 2.50663 / (2 * F.W[q]); bg = (1 - pt - pc) / ((1 - pt - pc) + c * (pt + pc)); print("field share in these stars without", q, "%.3f" % bg[k].mean(), "wide share %.2f" % (c * pc / ((1 - pt - pc) + c * (pt + pc)))[k].mean())
g = lambda r, s: np.exp(-.5 * (r / s)**2) / s / 2.50663; ph = m.phi1.values[k]
def L(p, z, e, fb, sb):
    a, b, w, mu, bg = np.exp(p[0]), np.exp(p[0]) + np.exp(p[1]), 1 / (1 + np.exp(-p[2])), p[3], 1 / (1 + np.exp(-p[4])); f = lambda s: (1 - fb) * g(z - mu, np.hypot(e, s)) + fb * g(z - mu, np.sqrt(e * e + s * s + sb * sb))
    return np.log((1 - bg) * ((1 - w) * f(a) + w * f(b)) + bg / 60).sum() - .5 * ((p[0] / 2)**2 + ((p[1] - 1) / 1.)**2 + (p[2] / 1.5)**2 + ((p[4] + 3.2) / .7)**2)
def mc(z, e, fb, sb, n=16000, seed=0):
    rng = np.random.default_rng(seed); x = np.array([0., 1., -.5, 0, -3.2]); s = np.array([.3, .3, .5, .2, .4]); l = L(x, z, e, fb, sb); O = []; sc = .7; a = 0
    for i in range(n):
        y = x + sc * s * rng.normal(size=5); r = L(y, z, e, fb, sb)
        if np.log(rng.random()) < r - l: x, l = y, r; a += 1
        O.append(x)
        if i % 300 == 299: sc *= np.exp(a / 300 - .25); a = 0
    O = np.array(O[n // 4:]); q = lambda s: "%.2f (%.2f %.2f; %.2f %.2f)" % tuple(np.percentile(s, [50, 16, 84, 2.5, 97.5])); b = np.exp(O[:, 0]) + np.exp(O[:, 1]); w = 1 / (1 + np.exp(-O[:, 2])); return "narrow %s wide %s share %.2f | total spread %s" % (q(np.exp(O[:, 0])), q(b), np.median(w), q(np.sqrt((1 - w) * np.exp(2 * O[:, 0]) + w * b * b)))
v = D["v"][k] - (T[1] @ P)[k]; u = D["u"][k] - (T[3] @ P)[k]; eV = m.V_ERR.values[k]; eU = D["eu"][k]; i = np.abs(u) < 30; print("beyond 30 km/s across:", (~i).sum())
print("ACROSS                         ", mc(u[i], eU[i], 0, 1), flush=True)
for f, fb in ((0, 0), (1.36, 0), (1., .06), (1.36, .06), (1.65, .06)): print("LINE OF SIGHT floor %.2f pairs %.2f" % (f, fb), mc(v[i], np.hypot(eV[i], f), fb, 12.), flush=True)
np.savez("data/clusters/r10/two.npz", v=v[i], u=u[i], eV=eV[i], eU=eU[i])
