"""Round 10: (b) two narrow tracks or one broad one in C-19? (d) does a more curved mean track remove the tie?"""
import sys; sys.argv = ["x", "both"]; exec(open("programs/clusters/src/sttie.py").read().split("src = open")[0]); src = open("programs/clusters/src/st3d.py").read().split("if __name__")[0]; sys.argv = ["x", "C-19"]; exec(compile(src, "st3d", "exec"))
def dens(r, C): q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); return np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3)
def run1(Y, X, B0=None):
    B = np.linalg.lstsq(X, Y, rcond=None)[0] if B0 is None else B0; m = X.shape[1]
    f = lambda t: -np.log(.97 * dens(Y - X @ t[6:].reshape(m, 3), cov(t[:6]) + E) + .03 / 120**3).sum() + ((t[3:6] / 30)**2).sum() + 1e6 * (np.abs(t[:3]).max() > 4)
    t = np.r_[2, 1.5, .8, -4, 0, 0, B.ravel()]
    for _ in range(3): t = minimize(f, t, method="L-BFGS-B", bounds=[(-1.5, 3.5)] * 3 + [(-40, 40)] * 3 + [(None, None)] * (3 * m)).x
    return -f(t), t
def run2(Y, X, t1):
    m = X.shape[1]; best = (-1e9, None); w, v = np.linalg.eigh(cov(t1[:6])); ax = v[:, 2] * np.sqrt(w[2])
    def f(t): R = Y - X @ t[10:].reshape(m, 3); C = cov(t[:6]) + E; h = 1 / (1 + np.exp(-t[9])); return -np.log(.97 * (h * dens(R - t[6:9] * (1 - h), C) + (1 - h) * dens(R + t[6:9] * h, C)) + .03 / 120**3).sum() + ((t[3:6] / 30)**2).sum()
    for a in (1.6, 2.5):
        for h in (-.8, 0., .8):
            t = np.r_[1, .8, .5, -1, 0, 0, a * ax, h, t1[6:]]
            for _ in range(2): z = minimize(f, t, method="L-BFGS-B", bounds=[(-1.5, 3.5)] * 3 + [(-40, 40)] * 3 + [(-60, 60)] * 3 + [(-3, 3)] + [(None, None)] * (3 * m)); t = z.x
            if -z.fun > best[0]: best = (-z.fun, t)
    return best
Pn = lambda k: np.stack([x**i for i in range(k + 1)], 1); l1, t1 = run1(Y, Pn(2)); s = np.sqrt(np.diag(cov(t1[:6]))); print("one track: ln L %.1f spreads" % l1, s.round(1), "tie %.2f" % (cov(t1[:6])[0, 1] / s[0] / s[1]))
for k in (3, 4): l, t = run1(Y, Pn(k)); s = np.sqrt(np.diag(cov(t[:6]))); print("(d) track of degree %d: ln L gain %.1f for %d numbers, spreads" % (k, l - l1, 3 * (k - 2)), s.round(1), "tie %.2f" % (cov(t[:6])[0, 1] / s[0] / s[1]))
l2, t2 = run2(Y, Pn(2), t1); s = np.sqrt(np.diag(cov(t2[:6]))); print("(b) two tracks: gain %.1f, offset" % (l2 - l1), t2[6:9].round(1), "share %.2f" % (1 / (1 + np.exp(-t2[9]))), "width left", s.round(1), flush=True)
rng = np.random.default_rng(3); g = []
for i in range(60): Ym = Pn(2) @ t1[6:].reshape(3, 3) + np.stack([rng.multivariate_normal(np.zeros(3), cov(t1[:6]) + e) for e in E]); a, ta = run1(Ym, Pn(2)); g.append(run2(Ym, Pn(2), ta)[0] - a)
print("broad mocks: gain median %.1f, 95 percent %.1f, as high as the data %.2f" % (np.median(g), np.percentile(g, 95), np.mean(np.array(g) >= l2 - l1)))
