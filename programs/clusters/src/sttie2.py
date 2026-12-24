"""Round 10: observed direction of the tie in parts of C-19 (all 47 stars). Track quadratic for all, 3 x 3 spread for each part on its own."""
import sys; sys.argv = ["x", "both"]; exec(open("programs/clusters/src/sttie.py").read().split("src = open")[0]); src = open("programs/clusters/src/st3d.py").read().split("if __name__")[0]; sys.argv = ["x", "C-19"]; exec(compile(src, "st3d", "exec"))
phi = x * F.HW["C-19"] + F.ME["C-19"]["phi1"]; import stplane as L; L.g.pot(np.exp(L.M.P0), 15.62)
X = mc(Y, 16000); tr = X[::20]; ang = lambda C: np.degrees(np.arctan2(np.linalg.eigh(C[:, :2, :2])[1][:, 1, 1], np.linalg.eigh(C[:, :2, :2])[1][:, 0, 1])); wr = lambda a, c: (a - c + 90) % 180 - 90 + c
for lab, k in (("all", phi > -99), ("phi1 < 14", phi < 14), ("phi1 > 14", phi >= 14)):
    Yk, Ek, xk = Y[k], E[k], x[k]; A = []; rng = np.random.default_rng(0)
    for t0 in tr[rng.integers(0, len(tr), 40)]:                                # track from the full fit, spread sampled on this part
        r = Yk - np.stack([xk * 0 + 1, xk, xk * xk], 1) @ t0[6:15].reshape(3, 3)
        def lp(p):
            if np.abs(p[:3]).max() > 4.5: return -1e12
            C = cov(p) + Ek; q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); d = np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3); s = np.diag(cov(p))**.5; return np.log(.97 * d + .03 / 120**3).sum() - .5 * ((p[3:6] / 15)**2).sum() - s.sum() / 40 + p[:3].sum()
        p = np.array([2., 1.5, .8, -4, 0, 0]); l = lp(p)
        for i in range(2500):
            y = p + rng.normal(size=6) * np.array([.15, .15, .3, 1.5, 1, 1]) * .7; m = lp(y)
            if np.log(rng.random()) < m - l: p, l = y, m
            if i > 500 and i % 50 == 0: A.append(cov(p))
    A = np.array(A); a = wr(ang(A), -45); s = np.sqrt(np.einsum("ijj->ij", A)); print("%-10s n %d angle %.0f (68: %.0f %.0f; 95: %.0f %.0f) | sight %.1f along %.1f across %.1f (95: %.1f %.1f)" % (lab, k.sum(), *np.percentile(a, [50, 16, 84, 2.5, 97.5]), *np.median(s, 0), *np.percentile(s[:, 2], [2.5, 97.5])), flush=True)
    for q in (.9, 1., 1.1):
        b, o, i = L.kicks(q); m = np.polyfit(L.PH, wr(np.degrees(np.arctan(o["orbit turned in its plane"][1] / o["orbit turned in its plane"][0])), -60), 2); e = o["kick along, pericentre 3 back"]; print("   distance %.1f: turned orbit %.0f, energy %.0f" % (18 * q, np.polyval(m, phi[k]).mean(), np.polyval(np.polyfit(L.PH, np.degrees(np.arctan(e[1] / e[0])), 2), phi[k]).mean()))
