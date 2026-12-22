"""Tracer density without quality cuts (they thin out the crowded inner part): counts of proper motion members from gs_<name>.parquet -> pn_<name>.json"""
import sys, json, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import dmprof as M, dmjeans as J; from scipy.optimize import minimize
def counts(n, gm):
    q = M.T.loc[n]; g = pd.read_parquet(f"data/clusters/ocen/gs_{n}.parquet"); g = g[g.phot_g_mean_mag < gm].reset_index(drop=True); a0, d0 = np.radians(q.ra), np.radians(q.dec); a, b = np.radians(g.ra.values), np.radians(g.dec.values); KM = M.KM
    x, y = np.cos(b) * np.sin(a - a0), np.sin(b) * np.cos(d0) - np.cos(b) * np.sin(d0) * np.cos(a - a0); g["r"] = np.arcsin(np.hypot(x, y)) * q.D * 1e3
    tr = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1))
    e, no, r = tr(a0, d0); E, N, _ = tr(a, b); V = KM * q.D * (q.pmra * e + q.pmdec * no) + q.rv * r; dx, dy = (g.pmra - E @ V / KM / q.D) * KM * q.D, (g.pmdec - N @ V / KM / q.D) * KM * q.D
    zp = (g.parallax - (1 / q.D - .03)) / np.hypot(g.parallax_error * 1.5, .05); W = 4 * np.hypot(q.sig0 / np.sqrt(1 + g.r / q.rhm), 1.5 * KM * q.D * np.hypot(g.pmra_error, g.pmdec_error) / 1.414); s = np.hypot(dx, dy); W = np.maximum(W, 10)
    ok = zp.abs() < 4; g["m"] = ok & (s < W); g["bgw"] = ok & (s > 45) & (s < 75); g["W2"] = W ** 2; return g, q
from scipy.interpolate import PchipInterpolator
NODE = np.log(np.array([.3, 2., 4., 7., 11., 16., 22., 30., 40., 52., 68., 90., 130., 300.])); _old = J.nu
def nu(p, r, rt):
    """three parameters: the old double power law. fourteen: ln density at NODE (smooth monotone curve)"""
    if len(p) < 14: return _old(p, r, rt)
    return np.exp(PchipInterpolator(NODE, np.asarray(p[:14]), extrapolate=True)(np.log(np.clip(r, .3, 300)))) * np.clip(1 - (r / (1.6 * rt)) ** 2, 0, 1)
J.nu = nu
def fitden(g, q, b, smooth=.6):
    n = np.histogram(g.r[g.m], b)[0]; nb = (g.bgw & (g.r > 40)).sum(); dens = nb / (75 ** 2 - 45 ** 2) / (np.pi * (g.r.max() ** 2 - 40 ** 2)); Rm = np.sqrt((b[1:] ** 2 + b[:-1] ** 2) / 2); A = np.pi * np.diff(b ** 2); W2 = np.array([g.W2[g.r.between(i, j)].median() for i, j in zip(b[:-1], b[1:])]); bg = dens * W2 * A; rj = q.rJnow; fr = np.array([.17, .5, .83])
    Rs = np.sqrt(b[:-1, None] ** 2 + (b[1:] ** 2 - b[:-1] ** 2)[:, None] * fr); sl = np.diff(NODE)
    def mod(p): s, sz = J.project(nu(p, J.rg, rj), Rs.ravel()); return s.reshape(Rs.shape).mean(1) * A + bg, sz
    def res(p):
        mu = mod(p)[0]; k = np.diff(p) / sl; dv = 2 * (np.sqrt(n + .375) - np.sqrt(mu + .375)); return np.r_[dv, np.diff(k) / smooth / 2., (k[0] + .3) / .3, np.maximum(k, 0) * 5]
    from scipy.optimize import least_squares; x0 = np.log(_old([np.log(q.rhm * .5), 3.2, 6.5], np.exp(NODE), 1e9)); x0 += np.log(n.sum() / (mod(x0)[0] - bg).sum()); r = least_squares(res, x0); mu, sz = mod(r.x); return r.x, n, mu, bg
if __name__ == "__main__":
    b = np.r_[2.5, 4, 5, 6.5, 8, 10, 13, 17, 22, 28, 35, 43, 52, 62, 75, 95]
    for n in sys.argv[1:]:
        for gm in (15.5, 16.5, 17.5):
            g, q = counts(n, gm); p, k, mu, bg = fitden(g, q, b); print(n, gm, np.round(p, 2), "\n  n ", k.tolist(), "\n  mu", mu.round(0).astype(int).tolist(), "\n  bg", bg.round(1).tolist(), "chi2 %.1f" % ((k - mu) ** 2 / mu).sum(), "slopes", (np.diff(p) / np.diff(NODE)).round(1).tolist())
            if gm == 16.5: json.dump(list(p), open(f"data/clusters/ocen/pn_{n}.json", "w"))
