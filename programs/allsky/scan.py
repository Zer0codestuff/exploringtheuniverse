"""Per-star statistics from the compact store. Robust capped chi2 (cap CAP per transit) for 5p, 7p, 9p, dark lens and circular orbit.

Noise: e^2 = s^2 * max(x, 1) + FLOOR^2, transits with multipeak or blended set are dropped.
Lens: point lens without annual parallax. For given (t0, tE, |u0|, sign) the direction and theta_E are linear, so the 4D grid is
exhaustive in direction. The best grid point is refined locally with iterative clipping.
Output columns: see COLS. data/allsky/stat/<name>.parquet, row-aligned with data/allsky/src/<name>.parquet
Usage: scan.py nproc [maxfiles]
"""
import os, sys, time, numpy as np, multiprocessing as mp
from numba import njit
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import store
FLOOR, CAP, PRE = 0.035, 25.0, 40.0
COLS = ["nt", "c5", "c7", "c9", "cl", "co", "t0", "tE", "u0", "thE", "phi", "P", "aphot", "plx", "eplx", "pmra", "pmdec", "acc_ra", "acc_de", "nin"]

def grid():
    g = []
    for tE in (0.09, 0.18, 0.36, 0.72, 1.44):
        for u0 in (0.35, 1.2, 3.0):
            st = 0.6 * tE * np.sqrt(1 + u0 ** 2)
            for t0 in np.arange(-3.2, 2.9 + st, st):
                g += [(t0, tE, u0), (t0, tE, -u0)]
    return np.array(g)
GRID = grid()
FREQ = np.arange(0.12, 24.0, 0.075)

@njit(cache=True, fastmath=True)
def qr(X, W, k, n, m):
    """Gram-Schmidt of the m whitened columns on the kept points. Returns Q (m x n, zero on dropped points)."""
    Q = np.zeros((m, n))
    for a in range(m):
        for i in range(n): Q[a, i] = X[a, i] * W[i] if k[i] else 0.
        for rep in range(2):
            for b in range(a):
                s = 0.
                for i in range(n): s += Q[a, i] * Q[b, i]
                for i in range(n): Q[a, i] -= s * Q[b, i]
        s = 0.
        for i in range(n): s += Q[a, i] ** 2
        s = 1 / np.sqrt(s) if s > 1e-20 else 0.
        for i in range(n): Q[a, i] *= s
    return Q

@njit(cache=True, fastmath=True)
def solve(X, y, W, k, n, m):
    """Weighted LSQ on kept points, small normal equations with scaling. Returns parameters and residuals (whitened) for all points."""
    A = np.zeros((m, m)); v = np.zeros(m)
    for i in range(n):
        if k[i]:
            w2 = W[i] * W[i]
            for a in range(m):
                v[a] += w2 * X[a, i] * y[i]
                for b in range(a + 1): A[a, b] += w2 * X[a, i] * X[b, i]
    d = np.zeros(m)
    for a in range(m): d[a] = 1 / np.sqrt(A[a, a] + 1e-30)
    for a in range(m):
        v[a] *= d[a]
        for b in range(a + 1): A[a, b] *= d[a] * d[b]; A[b, a] = A[a, b]
        A[a, a] += 1e-10
    p = np.linalg.solve(A, v) * d; r = np.empty(n)
    for i in range(n):
        s = y[i]
        for a in range(m): s -= p[a] * X[a, i]
        r[i] = s * W[i]
    return p, r

@njit(cache=True, fastmath=True)
def capped(r):
    s = 0.
    for i in range(len(r)): s += min(r[i] * r[i], CAP)
    return s

@njit(cache=True)
def robust(X, y, W, n, m, k0):
    """Capped-loss fit: iterate from two starts (all points, and the supplied mask); keep the lower capped chi2."""
    best = 1e30; pb = np.zeros(m); rb = np.zeros(n); kb = np.ones(n, np.bool_)
    for st in range(2):
        k = np.ones(n, np.bool_) if st == 0 else k0.copy()
        for it in range(8):
            p, r = solve(X, y, W, k, n, m); a = np.abs(r); c = capped(r)
            if c < best: best = c; pb = p; rb = r; kb = a < 5
            th = max(5., np.sort(a)[int(0.85 * n)]); kn = a <= th
            if (kn == k).all(): break
            k = kn
    return best, pb, rb, kb

@njit(cache=True, fastmath=True)
def lens_cols(t, S, C, n, t0, tE, u0, c1, c2):
    for i in range(n):
        x = (t[i] - t0) / tE; f = 1 / (x * x + u0 * u0 + 2); a = x * f; b = u0 * f
        c1[i] = a * S[i] - b * C[i]; c2[i] = b * S[i] + a * C[i]

@njit(cache=True, fastmath=True)
def gain(Q, yp, sw, cw, t, m, t0, tE, u0):
    """Chi2 gain of the two lens columns on m packed points. Q is (5, m), yp the projected whitened data, sw = sin(th)*W, cw = cos(th)*W."""
    a = b = c = v1 = v2 = 0.; g0 = g1 = g2 = g3 = g4 = h0 = h1 = h2 = h3 = h4 = 0.; q0 = Q[0]; q1 = Q[1]; q2 = Q[2]; q3 = Q[3]; q4 = Q[4]; it = 1 / tE; k0 = u0 * u0 + 2
    for i in range(m):
        x = (t[i] - t0) * it; f = 1 / (x * x + k0); p = x * f; q = u0 * f; X = p * sw[i] - q * cw[i]; Y = q * sw[i] + p * cw[i]
        a += X * X; b += X * Y; c += Y * Y; v1 += X * yp[i]; v2 += Y * yp[i]
        g0 += q0[i] * X; g1 += q1[i] * X; g2 += q2[i] * X; g3 += q3[i] * X; g4 += q4[i] * X
        h0 += q0[i] * Y; h1 += q1[i] * Y; h2 += q2[i] * Y; h3 += q3[i] * Y; h4 += q4[i] * Y
    a0 = a; c0 = c; a -= g0 * g0 + g1 * g1 + g2 * g2 + g3 * g3 + g4 * g4; c -= h0 * h0 + h1 * h1 + h2 * h2 + h3 * h3 + h4 * h4
    b -= g0 * h0 + g1 * h1 + g2 * h2 + g3 * h3 + g4 * h4; D = a * c - b * b
    if D <= 1e-6 * a0 * c0 or a <= 1e-4 * a0 or c <= 1e-4 * c0: return 0.
    return (c * v1 * v1 - 2 * b * v1 * v2 + a * v2 * v2) / D

@njit(cache=True)
def pack(X, y, W, t, S, C, k, n):
    """QR of the 5p design on kept points, everything compressed to them."""
    j = np.where(k)[0]; m = len(j); Q = qr(X[:, j], W[j], np.ones(m, np.bool_), m, 5); yp = y[j] * W[j]
    for a in range(5): yp = yp - (Q[a] * yp).sum() * Q[a]
    return Q, yp, S[j] * W[j], C[j] * W[j], t[j], m

@njit(cache=True)
def lens_scan(X, y, W, t, S, C, n, masks, GRID):
    """Grid search on each mask, local refinement of the best four, capped chi2 on all points."""
    best = 1e30; q = np.zeros(5); pout = np.zeros(7); rb = np.zeros(n); c1 = np.empty(n); c2 = np.empty(n); XL = np.empty((7, n)); XL[:5] = X[:5]
    for im in range(len(masks)):
        k = masks[im].copy()
        if im and (k == masks[0]).all(): continue
        if im == 2 and (k == masks[1]).all(): continue
        Q, yp, sw, cw, tk, m = pack(X, y, W, t, S, C, k, n); G = np.empty(len(GRID))
        for j in range(len(GRID)): G[j] = gain(Q, yp, sw, cw, tk, m, GRID[j, 0], GRID[j, 1], GRID[j, 2])
        used = 0; o = np.argsort(-G); done = np.zeros((4, 3))
        for j in o[:60]:
            g = GRID[j]; dup = False
            for z in range(used):
                if abs(done[z, 0] - g[0]) < 0.5 * g[1] and done[z, 2] * g[2] > 0 and abs(np.log(done[z, 1] / g[1])) < 0.8: dup = True
            if dup: continue
            done[used] = g; used += 1
            x = np.array([g[0], np.log(g[1]), g[2]]); step = np.array([0.3 * g[1], 0.35, 0.35 * abs(g[2])]); kk = k.copy()
            for rnd in range(2):                      # pattern search on this mask, then re-clip once around the lens model
                PK = (Q, yp, sw, cw, tk, m)
                if rnd:
                    if (kk == k).all(): break
                    PK = pack(X, y, W, t, S, C, kk, n)
                    step = np.array([0.15 * np.exp(x[1]), 0.15, 0.15 * max(abs(x[2]), .2)])
                f = gain(*PK, x[0], np.exp(x[1]), x[2])
                for it in range(40):
                    imp = False
                    for d in range(3):
                        for sg in (-1., 1.):
                            z = x.copy(); z[d] += sg * step[d]
                            if z[1] < np.log(0.02) or z[1] > np.log(4.) or abs(z[2]) > 6 or z[0] < t[0] - 1 or z[0] > t[-1] + 1: continue
                            fz = gain(*PK, z[0], np.exp(z[1]), z[2])
                            if fz > f: f = fz; x = z; imp = True
                    if not imp:
                        step = step * 0.5
                        if step[1] < 0.02: break
                lens_cols(t, S, C, n, x[0], np.exp(x[1]), x[2], c1, c2); XL[5] = c1; XL[6] = c2; p, r = solve(XL, y, W, kk, n, 7); c = capped(r)
                if c < best:
                    best = c; q[0] = x[0]; q[1] = np.exp(x[1]); q[2] = x[2]; q[3] = np.sqrt(p[5] ** 2 + p[6] ** 2); q[4] = np.arctan2(p[5], p[6]); pout = p; rb = r
                kn = np.abs(r) < 5
                if kn.sum() < max(12, 0.6 * n): break
                kk = kn
            if used == 3: break
    return best, q, pout, rb

@njit(cache=True, fastmath=True)
def orbit_grid(Q, yp, sw, cw, t, m, FREQ):
    """Chi2 gain of a circular orbit on a uniform frequency grid; the phase advances by rotation, so no trigonometry in the loop."""
    G = np.zeros(len(FREQ)); w0 = 2 * np.pi * FREQ[0]; dw = 2 * np.pi * (FREQ[1] - FREQ[0]); c = np.cos(w0 * t); s = np.sin(w0 * t); cd = np.cos(dw * t); sd = np.sin(dw * t)
    Z = np.empty((4, m)); A = np.empty((4, 4)); v = np.empty(4); g = np.empty((4, 5))
    for j in range(len(FREQ)):
        for i in range(m): Z[0, i] = c[i] * sw[i]; Z[1, i] = c[i] * cw[i]; Z[2, i] = s[i] * sw[i]; Z[3, i] = s[i] * cw[i]
        for a in range(4):
            z = Z[a]; x = 0.
            for i in range(m): x += z[i] * yp[i]
            v[a] = x
            for b in range(5):
                q = Q[b]; x = 0.
                for i in range(m): x += z[i] * q[i]
                g[a, b] = x
        for a in range(4):
            for b in range(a + 1):
                x = 0.; za = Z[a]; zb = Z[b]
                for i in range(m): x += za[i] * zb[i]
                for l in range(5): x -= g[a, l] * g[b, l]
                A[a, b] = x
            A[a, a] = A[a, a] * (1 + 1e-6) + 1e-9
        for a in range(4):                                            # in-place Cholesky, gain = |L^-1 v|^2
            for b in range(a + 1):
                x = A[a, b]
                for l in range(b): x -= A[a, l] * A[b, l]
                if a == b: A[a, a] = np.sqrt(max(x, 1e-12))
                else: A[a, b] = x / A[b, b]
            x = v[a]
            for l in range(a): x -= A[a, l] * v[l]
            v[a] = x / A[a, a]; G[j] += v[a] ** 2
        for i in range(m): x = c[i] * cd[i] - s[i] * sd[i]; s[i] = s[i] * cd[i] + c[i] * sd[i]; c[i] = x
    return G

@njit(cache=True)
def orbit_scan(X, y, W, t, S, C, n, masks, FREQ):
    """Circular orbit: best frequency on the grid (4 linear columns), capped chi2 after one re-clip."""
    best = 1e30; P = 0.; a0 = 0.; XO = np.empty((9, n)); XO[:5] = X[:5]
    for im in range(len(masks)):
        k = masks[im]
        if im and (k == masks[0]).all(): continue
        Q, yp, sw, cw, tk, m = pack(X, y, W, t, S, C, k, n); G = orbit_grid(Q, yp, sw, cw, tk, m, FREQ)
        for j in np.argsort(-G)[:3]:
            for df in (-0.03, -0.015, 0., 0.015, 0.03):
                f = FREQ[j] + df
                for i in range(n):
                    p = 2 * np.pi * f * t[i]; cc = np.cos(p); ss = np.sin(p); XO[5, i] = cc * S[i]; XO[6, i] = cc * C[i]; XO[7, i] = ss * S[i]; XO[8, i] = ss * C[i]
                kk = k
                for it in range(2):
                    p_, r = solve(XO, y, W, kk, n, 9); c = capped(r)
                    if c < best: best = c; P = 1 / f; a0 = np.sqrt((p_[5:] ** 2).sum() / 2)
                    kk = np.abs(r) < 5
                    if kk.sum() < max(14, 0.6 * n): break
    return best, P, a0

@njit(cache=True)
def star(t, th, w, s, x, fw, GRID, FREQ, PRE, force):
    out = np.full(20, np.nan); n = len(t); out[0] = n
    if n < 25: return out
    S = np.sin(th); C = np.cos(th); W = 1 / np.sqrt(s ** 2 * np.maximum(x, 1.) + FLOOR ** 2); X = np.empty((9, n))
    X[0] = S; X[1] = C; X[2] = fw; X[3] = t * S; X[4] = t * C; X[5] = .5 * t * t * S; X[6] = .5 * t * t * C; X[7] = t ** 3 / 6 * S; X[8] = t ** 3 / 6 * C
    k = np.ones(n, np.bool_)
    c5, p5, r5, k5 = robust(X, w, W, n, 5, k); out[1] = c5; out[13] = p5[2]; out[15] = p5[3]; out[16] = p5[4]
    Q = qr(X, W, k5, n, 5); zz = X[2] * W * k5
    for a in (0, 1): zz = zz - (Q[a] * zz).sum() * Q[a]
    out[14] = 1 / np.sqrt((zz * zz).sum() + 1e-30)
    c7, p7, r7, k7 = robust(X, w, W, n, 7, k5); c9, p9, r9, k9 = robust(X, w, W, n, 9, k5)
    out[2] = c7; out[3] = c9; out[17] = p7[5]; out[18] = p7[6]; out[19] = k5.sum()
    if c5 - (n - 5) < PRE and not force: return out
    masks = np.ones((3, n), np.bool_); masks[1] = k5; masks[2] = k9
    for m in (1, 2):
        if masks[m].sum() < max(15, 0.6 * n): masks[m] = True
    cl, q, p, r = lens_scan(X, w, W, t, S, C, n, masks, GRID); out[4] = cl; out[6:11] = q
    co, P, a = orbit_scan(X, w, W, t, S, C, n, masks[:2], FREQ); out[5] = co; out[11] = P; out[12] = a
    return out

@njit(cache=True)
def run(o, t, th, w, s, x, q, fw, GRID, FREQ, PRE):
    N = len(o) - 1; R = np.full((N, 20), np.nan)
    for i in range(N):
        j = np.arange(o[i], o[i + 1]); j = j[(q[o[i]:o[i + 1]] & 96) == 0]; j = j[np.argsort(t[j])]
        if len(j) >= 25: R[i] = star(t[j], th[j], w[j], s[j], x[j], fw[j], GRID, FREQ, PRE, False)
        else: R[i, 0] = len(j)
    return R

def one(nm):
    import pyarrow as pa, pyarrow.parquet as pq
    t0 = time.time(); o = f"{store.OUT}/stat/{nm}.parquet"
    d, s = store.load(nm); R = run(d["o"], d["t"], d["th"], d["w"], d["s"], d["x"], d["q"], d["fw"], GRID, FREQ, PRE).astype(np.float32)
    pq.write_table(pa.table({c: R[:, i] for i, c in enumerate(COLS)}), o + ".tmp", compression="zstd"); os.replace(o + ".tmp", o)
    return nm, len(s), int(np.isfinite(R[:, 4]).sum()), time.time() - t0

if __name__ == "__main__":
    os.makedirs(store.OUT + "/stat", exist_ok=True); done = {x[:-8] for x in os.listdir(store.OUT + "/stat") if x.endswith(".parquet")}
    T0 = time.time(); N = S = F = 0; mx = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9
    with mp.get_context("spawn").Pool(int(sys.argv[1])) as pool:
        while F < mx:                                             # keep following the ingest until it has finished
            todo = [n for n in store.names() if n not in done][:min(200, mx - F)]
            if not todo:
                if len(done) >= 12430 or not os.path.exists(store.OUT + "/ingest.lock"): break
                time.sleep(30); continue
            for r in pool.imap_unordered(one, todo):
                done.add(r[0]); N += r[1]; S += r[2]; F += 1
                if F % 50 == 0 or F == mx: print(time.strftime("%T"), F, len(done), f"stars {N/1e6:.2f}M scanned {S/1e6:.2f}M  {F/(time.time()-T0)*3600:.0f} files/h", flush=True)
