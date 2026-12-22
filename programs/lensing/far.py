"""Point-mass deflection far outside the Einstein ring, for one star: deflection = K * d / |d|^2 with d(t) = separation (straight line, relative parallax pr); parameters t0, impact b (mas), mu (mas/yr), phi, pr. far.py source_id file"""
import sys, os, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, chan_a, ofit
from scipy.optimize import least_squares
sid, nm = int(sys.argv[1]), sys.argv[2]; d, s = store.load(nm); i = int(np.where(s.source_id.values == sid)[0][0]); v, bad = chan_a.star(d, i); V = ofit.visits(v, 0.); t, th, w, e, _, fw, pE, pN = V; S, C = np.sin(th), np.cos(th); X = np.array([S, C, fw, t * S, t * C])
for sv in (0., .05):
    W = 1 / np.sqrt(e ** 2 + sv ** 2)
    def r(q, full=False):
        t0, lb, lm, f, pr = q; b, m = np.exp(lb), np.exp(lm); x = (t - t0) * m; a = x * np.sin(f) + b * np.cos(f) - pr * pE; c = x * np.cos(f) - b * np.sin(f) - pr * pN; D = (S * a + C * c) / (a * a + c * c); A = np.vstack([X, D]) * W; p, *_ = np.linalg.lstsq(A.T, w * W, rcond=None); z = w * W - p @ A; return (z, p, np.sqrt(np.diag(np.linalg.inv(A @ A.T)))) if full else z
    out = []
    for f in np.arange(12) * np.pi / 6:
        for b in (20., 60., 200.):
            for m in (20., 60., 150.):
                try: z = least_squares(r, [1.4, np.log(b), np.log(m), f, 1.], x_scale=[.05, .1, .1, .1, 1.], bounds=([-4, 0, 0, -50, 0], [4, 8, 8, 50, 100]))
                except Exception: continue
                p = r(z.x, True)[1]
                if p[5] > 0: out.append((2 * z.cost, *z.x[:1], *np.exp(z.x[1:3]), z.x[3] % (2 * np.pi), z.x[4], p[5], p[2]))
    out.sort(); print("sv", sv, "n", len(t)); [print(np.round(o, 3), "M*pirel*8.144 = K; M(pirel=5 mas) = %.2f" % (o[6] / 8.144 / 5)) for o in out[:6]]
print("ln det sv0", 2 * np.log(e).sum())
