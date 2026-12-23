"""Round 6: calibration on the same stars and control with the observed mass profile. ocbhcal.py -> data/clusters/r6/cal.json"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F, ocbhfit as E, ocbhrun as U
from scipy.optimize import nnls
AB = np.array([.12, .25, .5, 1., 2., 4.]); u = np.geomspace(1e-3, 60, 3000)
def basis(R, w):                                                            # surface profile as a sum of Plummer spheres plus a constant background
    e = np.r_[0, np.geomspace(.06, 6, 28)]; c = .5 * (e[1:] + e[:-1]); ar = np.pi * (e[1:] ** 2 - e[:-1] ** 2); N = np.histogram(R, e, weights=w)[0]; s = np.sqrt(np.histogram(R, e, weights=w ** 2)[0] + 1); cum = lambda a: e ** 2 / (e ** 2 + a ** 2); M = np.c_[tuple(np.diff(cum(a)) for a in AB) + (ar / 113.,)]; x = nnls(M / s[:, None], N / s)[0]; return x[:-1] / x[:-1].sum(), x[-1] / x.sum()
def jeans(wn, wm):                                                          # sigma^2(r) in G M / a, tracers wn, mass wm
    nu = sum(w * 3 / 4 / np.pi / a ** 3 * (1 + (u / a) ** 2) ** -2.5 for w, a in zip(wn, AB)); M = sum(w * u ** 3 / (u ** 2 + a ** 2) ** 1.5 for w, a in zip(wm, AB)); y = nu * M / u ** 2; I = np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(u))[::-1])[::-1], 0]; return u, I / nu
def segs(s):
    m = np.interp(s.MG, [-2, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9.5, 11], [4, 2.9, 2.2, 1.75, 1.4, 1.15, .95, .8, .7, .62, .5, .35]).astype(float); wn, bg = basis(s.R.values, np.ones(len(s))); wm, _ = basis(s.R.values, m); h = m > np.quantile(m, .8); wh, _ = basis(s.R.values[h], m[h]); print("profile weights, numbers", dict(zip(AB, wn.round(2))), "mass", wm.round(2), "heaviest fifth", wh.round(2), "background", round(bg, 2)); return {"numbers": jeans(wn, wn), "mass": jeans(wn, wm), "mass + 15 percent remnants": jeans(wn, .85 * wm + .15 * wh)}
if __name__ == "__main__":
    s = U.load(); z = np.load(U.O + "state0.npz"); b, h, q = z["b"], z["h"], z["q"]; S = segs(s); J = {}
    for f in (0., .01, .02, .04):
        r = [E.best(U.ln(U.fit(U.fake(s, f, b, h, q, 1000 + int(1e4 * f) + k)))) for k in range(6)]; r = np.array(r); J[f"f{f}"] = r.tolist(); print(f"true f {f}: fitted {r[:, 0].mean():.4f} +- {r[:, 0].std():.4f} (one run), gain {r[:, 1].round(1)}, 95 percent upper {r[:, 2].mean():.3f}", flush=True)
    for n, g in S.items(): r = np.array([E.best(U.ln(U.fit(U.fake(s, 0., b, h, q, 5000 + k, seg=g)))) for k in range(4)]); J[n] = r.tolist(); print(f"no dark mass, profile '{n}': fitted {r[:, 0].mean():.4f} +- {r[:, 0].std():.4f}, gain {r[:, 1].round(1)}", flush=True)
    json.dump(J, open(U.O + "cal.json", "w"))
