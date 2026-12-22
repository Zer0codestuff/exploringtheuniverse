"""Single-visit robustness of a channel A star: robust.py source_id ...
Astrometric 2 ln L gain of the lens over no lens, over the best orbit of any period and over a brightening neighbour, dropping each visit, each scan direction pair (two fields of view / 6 h neighbours) and each month in turn; repeating bumps in the Gaia light curve."""
import sys, os, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import look, nestA, ofit, odd
from refine import lens_vec
def gain(V, ph, ra, de, S, sel, psel=None):
    E = np.empty(0); W = ofit.Merged([x[sel] for x in V]); k = np.ones(len(ph[0]), bool) if psel is None else psel; A = (W, tuple(x[k] for x in ph), (E, E, E), ra, de); D = ofit.prep(ofit.visits(W, 0.), A[1], A[2], ra, de); m = dict(M); m["a"] = np.ones(sel.sum(), bool); m["g"] = M["g"][k]
    f = {n: ofit.fit(D, S, g, m, mode=k_) for n, g, k_ in (("L", 1, 1.), ("0", 0, 1.), ("V", 0, 0.))}; return f["0"]["chi2"] - f["L"]["chi2"], f["V"]["chi2"] - f["L"]["chi2"], f["L"]["thE"], f["L"]["ethE"]
for sid in map(int, sys.argv[1:]):
    D, S, M = nestA.setup(sid); r, v, tp, m, ra, de = look.get(sid); ph = (tp, m, np.full(len(m), r.p_noise)); V = ofit.visits(v, 0.); t = V[0]; n = len(t); al = np.ones(n, bool); b = gain(V, ph, ra, de, S, al); q = ofit.fit(D, S, 1, M, mode=1.)["q"]; tE = np.exp(q[1]); print(sid, "visits", n, "transits", len(v[0]), "all: gain over none %.1f, over neighbour %.1f, thE %.2f+-%.2f" % b)
    nt = [int((np.abs(v[0] - a) < .006).sum()) for a in t]; near = np.argsort(np.abs(t - q[0]))[:14]; G = []
    for i in range(n): s = al.copy(); s[i] = False; G.append((*gain(V, ph, ra, de, S[::3] + [q], s), i))
    G = sorted(G); print("drop one visit, five worst:"); [print("   t %.3f (%d transits, %.1f tE from peak) gain %.1f / %.1f thE %.2f+-%.2f" % (t[g[4]], nt[g[4]], (t[g[4]] - q[0]) / tE, *g[:4])) for g in G[:5]]; print("   worst over neighbour %.1f; range of thE %.2f to %.2f" % (min(g[1] for g in G), min(g[2] for g in G), max(g[2] for g in G)))
    g_ = np.cumsum(np.r_[0, np.diff(np.sort(t)) > .04]); o = np.argsort(t); H = []
    for k in range(g_.max() + 1): s = al.copy(); s[o[g_ == k]] = False; H.append((*gain(V, ph, ra, de, S[::3] + [q], s), t[o[g_ == k]].mean(), (g_ == k).sum()))
    H = sorted(H); print("drop a whole epoch (visits within 15 d):"); [print("   t %.3f (%d visits) gain %.1f / %.1f thE %.2f+-%.2f" % (h[4], h[5], *h[:4])) for h in H[:4]]
    k = np.abs(tp - q[0]) < 3 * tE; A = np.empty(len(tp)); pE, pN = D["G"][3], D["G"][4]; ofit.amp(q, tp, pE, pN, A); x = -2.5 * np.log10(A); base = np.median((m - x)); res = m - x - base; sg = 1.4826 * np.median(np.abs(res)); print("light curve: %d points, scatter %.2f mmag; in event (|t-t0|<3tE) %d points at t %s" % (len(tp), 1e3 * sg, k.sum(), np.round(np.sort(tp[k]), 3)))
    g = np.arange(-2.9, 2.55, .02); Y = []
    for c in g:                                                                           # same shape at every other time
        z = ((tp - c) / tE) ** 2; u2 = z + q[2] ** 2; s = 2.5 * np.log10((u2 + 2) / np.sqrt(u2 * (u2 + 4))); s = s - s.mean(); y = -(m - np.median(m)); w = np.abs(tp - c) < 1.5 * tE
        if w.sum() < 2: continue
        sm = y.mean(); a = (s * (y - sm)).sum() / (s * s).sum(); Y.append((a * np.sqrt((s * s).sum()) / sg, a, c, w.sum()))
    Y = np.array(Y); print("bump search with the event shape: at the event S/N %.1f; best elsewhere" % Y[np.abs(Y[:, 2] - q[0]) < 2 * tE, 0].max(), np.round(sorted(Y[np.abs(Y[:, 2] - q[0]) > 3 * tE].tolist(), reverse=True)[:3], 2).tolist(), "deepest dip", np.round(min(Y[np.abs(Y[:, 2] - q[0]) > 3 * tE].tolist()), 2).tolist())
