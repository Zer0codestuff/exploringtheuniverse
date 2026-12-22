"""Photometric point-lens bump search for sparse Gaia light curves, with dips as the control sample.
scan_lc(t, m, e) -> [n, noise, chi2 const, chi2 linear trend, chi2 bump, t0, tE, u0, chi2 dip, t0, tE, u0, chi2 sine, freq, n points above 3 sigma]. Residuals capped at 5 sigma."""
import numpy as np
from numba import njit
def grid():
    g = []
    for tE in (.06, .12, .24, .48, .96):
        for u0 in (.2, .5, 1., 1.6, 2.5):
            st = .5 * tE * max(u0, .5)
            for t0 in np.arange(-3.0, 2.7 + st, st): g.append((t0, tE, u0))
    return np.array(g)
GRID = grid(); FREQ = np.arange(.1, 12, .05)
@njit(cache=True, fastmath=True)
def shape(t, t0, tE, u0, d):
    for i in range(len(t)):
        x = (t[i] - t0) / tE; u2 = x * x + u0 * u0; d[i] = -1.0857362 * np.log((u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-12))
@njit(cache=True, fastmath=True)
def chi(m, e, d, sg, k):
    """Capped chi2 after solving the baseline; one re-weighting pass."""
    a = 0.; b = 0.
    for i in range(len(m)):
        if k[i]: w = 1 / e[i] ** 2; a += w * (m[i] - sg * d[i]); b += w
    g = a / b; a = 0.; b = 0.
    for i in range(len(m)):
        r = (m[i] - sg * d[i] - g) / e[i]; w = 1 / e[i] ** 2 / (1 + (r / 3) ** 2); a += w * (m[i] - sg * d[i]); b += w
    g = a / b; c = 0.
    for i in range(len(m)):
        r = (m[i] - sg * d[i] - g) / e[i]; c += min(r * r, 25.)
    return c
@njit(cache=True)
def scan_lc(t, m, ef, GRID, FREQ, quiet):
    """quiet: floor on the noise (mag), the typical scatter of constant stars at this magnitude."""
    n = len(t); out = np.full(15, np.nan); out[0] = n
    if n < 20: return out
    md = np.median(m); dd = np.diff(m); sc = 1.4826 * np.median(np.abs(dd - np.median(dd))) / 1.41421; e = np.sqrt(ef ** 2 + max(sc ** 2 - np.median(ef) ** 2, 0.) + quiet ** 2); out[1] = np.median(e)
    z = np.zeros(n); k = np.abs(m - md) < 6 * np.maximum(e, 1.4826 * np.median(np.abs(m - md))); out[2] = chi(m, e, z, 1., k); al = np.ones(n, np.bool_)
    w = k / e ** 2; tb = (w * t).sum() / w.sum(); mb = (w * m).sum() / w.sum(); sl = (w * (t - tb) * (m - mb)).sum() / (w * (t - tb) ** 2).sum(); out[3] = np.minimum(((m - mb - sl * (t - tb)) / e) ** 2, 25.).sum()
    for q in range(2):
        sg = 1. if q == 0 else -1.; best = 1e30; x = np.zeros(3); d = np.empty(n); sm = np.sort(m); eg = np.sqrt(e ** 2 + (.12 * (sm[int(.96 * n)] - sm[int(.04 * n)])) ** 2); G = np.empty(len(GRID))
        for j in range(len(GRID)): shape(t, GRID[j, 0], GRID[j, 1], GRID[j, 2], d); G[j] = chi(m, eg, d, sg, al)
        done = np.zeros((6, 2)); nd = 0
        for j in np.argsort(G)[:80]:                                                             # refine up to six distinct starts with the true errors
            dup = False
            for z in range(nd):
                if abs(done[z, 0] - GRID[j, 0]) < .5 * GRID[j, 1] and abs(np.log(done[z, 1] / GRID[j, 1])) < .1: dup = True
            if dup: continue
            done[nd, 0] = GRID[j, 0]; done[nd, 1] = GRID[j, 1]; nd += 1; y0 = np.array([GRID[j, 0], np.log(GRID[j, 1]), GRID[j, 2]])
            for stage in range(2):
                ee = eg if stage == 0 else e; shape(t, y0[0], np.exp(y0[1]), y0[2], d); f = chi(m, ee, d, sg, al); st = np.array([.25 * np.exp(y0[1]), .3, .25 * max(y0[2], .2)]) * (1. if stage == 0 else .3)
                for it in range(40):
                    imp = False
                    for a in range(3):
                        for s in (-1., 1.):
                            y = y0.copy(); y[a] += s * st[a]
                            if y[2] < .01 or y[2] > 4 or y[1] < np.log(.02) or y[1] > np.log(3.) or y[0] < t[0] - .5 or y[0] > t[-1] + .5: continue
                            shape(t, y[0], np.exp(y[1]), y[2], d); c = chi(m, ee, d, sg, al)
                            if c < f: f = c; y0 = y; imp = True
                    if not imp:
                        st = st * .5
                        if st[1] < .01: break
            if f < best: best = f; x = y0
            if nd == 6: break
        out[4 + 4 * q] = best; out[5 + 4 * q] = x[0]; out[6 + 4 * q] = np.exp(x[1]); out[7 + 4 * q] = x[2]
        if q == 0: shape(t, x[0], np.exp(x[1]), x[2], d); out[14] = ((-d) > 3 * e).sum()
    best = 1e30
    for f in FREQ:                                                                                # sinusoid, 3 linear terms
        c_ = np.cos(2 * np.pi * f * t); s_ = np.sin(2 * np.pi * f * t); X = np.stack((np.ones(n), c_, s_)); A = np.zeros((3, 3)); v = np.zeros(3)
        for a in range(3):
            v[a] = (X[a] * m * w).sum()
            for b in range(3): A[a, b] = (X[a] * X[b] * w).sum()
            A[a, a] *= 1 + 1e-9
        p = np.linalg.solve(A, v); c = np.minimum(((m - p[0] - p[1] * c_ - p[2] * s_) / e) ** 2, 25.).sum()
        if c < best: best = c; out[13] = f
    out[12] = best; return out

@njit(cache=True)
def climb(t, m, e, sg, y0, al, d):
    shape(t, y0[0], np.exp(y0[1]), y0[2], d); f = chi(m, e, d, sg, al); st = np.array([.2 * np.exp(y0[1]), .3, .25 * max(y0[2], .2)])
    for it in range(30):
        imp = False
        for a in range(3):
            for s in (-1., 1.):
                y = y0.copy(); y[a] += s * st[a]
                if y[2] < .01 or y[2] > 4 or y[1] < np.log(.02) or y[1] > np.log(3.) or y[0] < t[0] - .5 or y[0] > t[-1] + .5: continue
                shape(t, y[0], np.exp(y[1]), y[2], d); c = chi(m, e, d, sg, al)
                if c < f: f = c; y0 = y; imp = True
        if not imp:
            st = st * .5
            if st[1] < .02: break
    return f, y0

@njit(cache=True)
def fast_lc(t, m, s, tc, wd, amp, sg, FREQ):
    """Seeded version of scan_lc for one sign. tc, wd, amp: centre, width [yr] and depth [mag] of the best box. Same columns, unused ones NaN."""
    n = len(t); e = np.full(n, np.sqrt(s ** 2 + .002 ** 2)); out = np.full(15, np.nan); out[0] = n; out[1] = e[0]; al = np.ones(n, np.bool_); d = np.zeros(n); out[2] = chi(m, e, d, 1., al)
    tb = t.mean(); mb = m.mean(); sl = ((t - tb) * (m - mb)).sum() / ((t - tb) ** 2).sum(); out[3] = np.minimum(((m - mb - sl * (t - tb)) / e) ** 2, 25.).sum(); alt = min(out[2], out[3])
    if alt < n + 25: return out
    A = 10 ** (.4 * min(max(amp, .002), 3.)); u = np.sqrt(2 * A / np.sqrt(A * A - 1) - 2); best = 1e30; x = np.zeros(3)
    for f in (.25, .6, 1.4):
        for g in (.6, 1.1):
            c, y = climb(t, m, e, sg, np.array([tc, np.log(max(wd * f, .03)), min(max(u * g, .02), 3.8)]), al, d)
            if c < best: best = c; x = y
    q = 4 if sg > 0 else 8; out[q] = best; out[q + 1] = x[0]; out[q + 2] = np.exp(x[1]); out[q + 3] = x[2]
    if best > alt - 40 or best > 2.5 * n: return out
    shape(t, x[0], np.exp(x[1]), x[2], d); out[14] = ((-d) > 3 * e).sum(); w = 1 / e ** 2; bb = 1e30
    for f in FREQ:
        a = np.cos(2 * np.pi * f * t); b = np.sin(2 * np.pi * f * t); X = np.stack((np.ones(n), a, b)); M = np.zeros((3, 3)); v = np.zeros(3)
        for i in range(3):
            v[i] = (X[i] * m * w).sum()
            for j in range(3): M[i, j] = (X[i] * X[j] * w).sum()
            M[i, i] *= 1 + 1e-9
        p = np.linalg.solve(M, v); c = np.minimum(((m - p[0] - p[1] * a - p[2] * b) / e) ** 2, 25.).sum()
        if c < bb: bb = c; out[13] = f
    out[12] = bb; return out
