"""Astrometry-only fit, then the light curve it predicts: blindpred.py source_id [nlive]. The posterior uses no photometry (thetaE marginalised); parameters t0, ln tE, u0, piE vector with flat priors (|u0| < 6, tE 5 d to 3 yr, t0 anywhere in the mission).
Prints the predicted time, height and width of the brightening against a photometry-only point-lens fit, and the chi2 of the light curve for posterior draws."""
import sys, os, numpy as np, dynesty
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import look, ofit, ephem
from refine import lens_vec
from scipy.optimize import least_squares
sid = int(sys.argv[1]); r, v, tp, m, ra, de = look.get(sid); V = ofit.visits(v, 0.); t, th, y, s, _, fw, pE, pN = V; S, C = np.sin(th), np.cos(th); n = len(t); W = 1 / np.hypot(s, .02); X = np.array([S, C, fw, t * S, t * C]) * W; Q = np.linalg.qr(X.T)[0]; yp = y * W; yp = yp - Q @ (Q.T @ yp); c0 = yp @ yp; gE, gN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de)
def pt(u): return np.array([-2.94 + 5.5 * u[0], np.log(5 / 365.25) + u[1] * np.log(3 * 365.25 / 5), 12 * (u[2] - .5), 2 * u[3] - 1, 2 * u[4] - 1])
def ll(x):
    q = np.array([x[0], x[1], x[2], np.arctan2(x[3], x[4]), np.log(max(np.hypot(x[3], x[4]), 1e-4))]); z = np.empty(n); d = np.empty(n); lens_vec(q, t, S, C, pE, pN, n, z, d); z = z * W; z = z - Q @ (Q.T @ z); a = z @ z + 1e-9; th = max(z @ yp / a, 0.); return -.5 * (c0 - 2 * th * (z @ yp) + th * th * a) - .5 * np.log(a), np.array([th])
S_ = dynesty.NestedSampler(ll, pt, 5, nlive=int(sys.argv[2]) if len(sys.argv) > 2 else 800, sample="rwalk", walks=40, blob=True, rstate=np.random.default_rng(3)); S_.run_nested(dlogz=.2, print_progress=False); z = S_.results; g = np.random.default_rng(1); w = np.exp(z.logwt - z.logz[-1]); i = g.choice(len(w), 3000, p=w / w.sum()); P = z.samples[i]; TH = z.blob[i][:, 0]
def dm(x, tt=None, e=gE, no=gN):
    A = np.empty(len(tp)); ofit.amp(np.array([x[0], x[1], x[2], np.arctan2(x[3], x[4]), np.log(max(np.hypot(x[3], x[4]), 1e-4))]), tp, e, no, A); return 2500 * np.log10(A)
Y = 1e3 * (np.median(m) - m); ev = lambda x: (lambda D: (D.max(), tp[D.argmax()]))(dm(x))
D = np.array([dm(x) for x in P]); pk = 2500 * np.log10((P[:, 2] ** 2 + 2) / np.abs(P[:, 2]) / np.sqrt(P[:, 2] ** 2 + 4)); sg = 1.4826 * np.median(np.abs(np.diff(Y))) / np.sqrt(2); sg = max(sg, r.p_noise * 1e3); c = ((Y - D - (Y - D).mean(1)[:, None]) ** 2).sum(1) / sg ** 2; f0 = ((Y - Y.mean()) ** 2).sum() / sg ** 2
q = lambda a: "%.3f (%.3f to %.3f)" % tuple(np.quantile(a, [.5, .16, .84]))
print(sid, "visits", n, "chi2 no lens %.1f best lens %.1f" % (c0, -2 * z.logl.max())); print("ASTROMETRY ONLY  t0", q(P[:, 0]), " tE d", q(np.exp(P[:, 1]) * 365.25), " |u0|", q(np.abs(P[:, 2])), " thE", q(TH), " peak mmag", q(pk))
def pf(x): u2 = ((tp - x[0]) / np.exp(x[1])) ** 2 + x[2] ** 2; return (Y - x[3] - 2500 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4)))) / sg
o = min((least_squares(pf, [a, np.log(b), u, 0.], loss="soft_l1") for a in np.quantile(P[:, 0], [.2, .5, .8]) for b in (.05, .1, .3) for u in (1., 2., 3.)), key=lambda k: k.cost); cv = np.linalg.inv(o.jac.T @ o.jac); e = np.sqrt(np.diag(cv)); print("PHOTOMETRY ONLY  t0 %.3f+-%.3f  tE %.1f d (x/ %.2f)  |u0| %.2f+-%.2f  peak %.1f mmag" % (o.x[0], e[0], np.exp(o.x[1]) * 365.25, np.exp(e[1]), abs(o.x[2]), e[2], 2500 * np.log10((o.x[2] ** 2 + 2) / abs(o.x[2]) / np.sqrt(o.x[2] ** 2 + 4))))
print("light curve chi2 (n %d, sigma %.1f mmag): flat %.1f, photometric fit %.1f, astrometric prediction median %.1f, best %.1f; posterior mass with chi2 below flat - 50: %.2f" % (len(Y), sg, f0, (pf(o.x) ** 2).sum(), np.median(c), c.min(), (c < f0 - 50).mean()))
np.savez(f"{R}/data/lensing/blind_{sid}.npz", P=P, TH=TH, D=D, tp=tp, Y=Y, sg=sg, phot=o.x)
