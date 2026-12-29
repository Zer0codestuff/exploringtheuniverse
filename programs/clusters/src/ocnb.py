"""Round 11: own direct N-body models of open clusters on their present orbits, Newton or Milgrom's law (as in 2411.13675: a = nu(|gN|/a0) gN with gN = cluster + Galaxy).
The Galaxy field is the same in both (gN of the Galaxy = mu(g/a0) g). Units pc, Myr, Msun. ocnb.py cluster law seed [M0 rh0]"""
import sys, os, numpy as np, pandas as pd, numba as nb, time
G = 0.00449850; KM = 1.0227122; A0 = 3.873; AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])
SX, SV = np.array([-8122., 0, 20.8]), np.array([12.9, 245.6, 7.78]) * KM
@nb.njit(fastmath=True, cache=True)
def gal(x, a, n, flat=0.):
    """same Galaxy as in the stream work: bulge, nucleus, NFW halo, disc; or a flat rotation curve (the published control)"""
    if flat > 0:
        for i in range(n):
            w = -flat * flat / (x[i, 0]**2 + x[i, 1]**2 + x[i, 2]**2); a[i, 0] = w * x[i, 0]; a[i, 1] = w * x[i, 1]; a[i, 2] = w * x[i, 2]
        return
    for i in range(n):
        X, Y, Z = x[i, 0], x[i, 1], x[i, 2]; r = np.sqrt(X * X + Y * Y + Z * Z); f = G * 5e9 / (r * (r + 1000.)**2) + G * 1.71e9 / (r * (r + 70.)**2) + G * 5.4e11 * 1.0440515532880157 * (np.log1p(r / 15620.) - r / (r + 15620.)) / r**3
        zb = np.sqrt(Z * Z + 280.**2); Q = G * 6.8e10 / (X * X + Y * Y + (3000. + zb)**2)**1.5; a[i, 0] = -(f + Q) * X; a[i, 1] = -(f + Q) * Y; a[i, 2] = -(f + Q * (3000. + zb) / zb) * Z
@nb.njit(fastmath=True, cache=True)
def force(x, m, c, n, mond, e2, a, out, idx, flat=0.):
    """self gravity of the stars within 60 pc of the centre c on all stars, plus the Galaxy"""
    gal(x, a, n, flat); k = 0
    for i in range(n):
        if (x[i, 0] - c[0])**2 + (x[i, 1] - c[1])**2 + (x[i, 2] - c[2])**2 < 3600.: idx[k] = i; k += 1
    for i in range(n): out[i, 0] = 0.; out[i, 1] = 0.; out[i, 2] = 0.
    M = 0.; B = np.empty((4, k)); X, Y, Z, W = B[0], B[1], B[2], B[3]
    for p in range(k): i = idx[p]; X[p] = x[i, 0] - c[0]; Y[p] = x[i, 1] - c[1]; Z[p] = x[i, 2] - c[2]; W[p] = G * m[i]; M += m[i]
    for p in range(k):                                                         # full double loop over packed arrays: slower on paper, vectorised in practice
        xi = X[p]; yi = Y[p]; zi = Z[p]; ax = 0.; ay = 0.; az = 0.
        for q in range(k): dx = X[q] - xi; dy = Y[q] - yi; dz = Z[q] - zi; r2 = dx * dx + dy * dy + dz * dz + e2; w = W[q] / (r2 * np.sqrt(r2)); ax += w * dx; ay += w * dy; az += w * dz
        i = idx[p]; out[i, 0] = ax; out[i, 1] = ay; out[i, 2] = az
    for i in range(n):
        dx = c[0] - x[i, 0]; dy = c[1] - x[i, 1]; dz = c[2] - x[i, 2]; r2 = dx * dx + dy * dy + dz * dz
        if r2 >= 3600.: w = G * M / (r2 * np.sqrt(r2)); out[i, 0] = w * dx; out[i, 1] = w * dy; out[i, 2] = w * dz                      # far stars feel the cluster as a point
        if mond:
            g = np.sqrt(a[i, 0]**2 + a[i, 1]**2 + a[i, 2]**2) / A0; mu = g / np.sqrt(1 + g * g); s0 = mu * a[i, 0] + out[i, 0]; s1 = mu * a[i, 1] + out[i, 1]; s2 = mu * a[i, 2] + out[i, 2]; y = np.sqrt(s0 * s0 + s1 * s1 + s2 * s2) / A0; nu = np.sqrt(.5 + np.sqrt(.25 + 1 / (y * y))); a[i, 0] = nu * s0; a[i, 1] = nu * s1; a[i, 2] = nu * s2
        else: a[i, 0] += out[i, 0]; a[i, 1] += out[i, 1]; a[i, 2] += out[i, 2]
@nb.njit(fastmath=True, cache=True)
def center(x, m, c, n):
    for rc in (15., 8., 5., 5.):
        s = 0.; p = 0.; q = 0.; w = 0.
        for i in range(n):
            if (x[i, 0] - c[0])**2 + (x[i, 1] - c[1])**2 + (x[i, 2] - c[2])**2 < rc * rc: s += m[i]; p += m[i] * (x[i, 0] - c[0]); q += m[i] * (x[i, 1] - c[1]); w += m[i] * (x[i, 2] - c[2])
        if s > 0: c[0] += p / s; c[1] += q / s; c[2] += w / s
@nb.njit(fastmath=True, cache=True)
def evolve(x, v, m, c, vc, T, dt, mond, e2, flat=0.):
    n = len(m); a = np.zeros((n, 3)); o = np.zeros((n, 3)); idx = np.zeros(n, np.int64); force(x, m, c, n, mond, e2, a, o, idx, flat); N = int(T / dt)
    for s in range(N):
        for i in range(n):
            for k in range(3): v[i, k] += a[i, k] * dt / 2; x[i, k] += v[i, k] * dt
        for k in range(3): c[k] += vc[k] * dt
        if s % 4 == 0:
            c0 = c[0]; c1 = c[1]; c2 = c[2]; center(x, m, c, n); s0 = 0.; vx = 0.; vy = 0.; vz = 0.
            for i in range(n):
                if (x[i, 0] - c[0])**2 + (x[i, 1] - c[1])**2 + (x[i, 2] - c[2])**2 < 64.: s0 += m[i]; vx += m[i] * v[i, 0]; vy += m[i] * v[i, 1]; vz += m[i] * v[i, 2]
            if s0 > 0: vc[0] = vx / s0; vc[1] = vy / s0; vc[2] = vz / s0
        force(x, m, c, n, mond, e2, a, o, idx, flat)
        for i in range(n):
            for k in range(3): v[i, k] += a[i, k] * dt / 2
def orbit(x, v, T, dt=.05):
    x, v = np.array(x, float)[None], np.array(v, float)[None]; a = np.zeros((1, 3)); gal(x, a, 1)
    for _ in range(int(abs(T) / dt)): h = np.sign(T) * dt; v += a * h / 2; x += v * h; gal(x, a, 1); v += a * h / 2
    return x[0], v[0]
def now(ra=None, dec=None, l=None, b=None, d=None, pmra=None, pmdec=None, rv=None):
    """place and speed in the Galaxy from what is seen"""
    if ra is None: u = AG.T @ np.array([np.cos(np.radians(b)) * np.cos(np.radians(l)), np.cos(np.radians(b)) * np.sin(np.radians(l)), np.sin(np.radians(b))]); ra, dec = np.degrees(np.arctan2(u[1], u[0])), np.degrees(np.arcsin(u[2]))
    A, D = np.radians(ra), np.radians(dec); r = np.array([np.cos(D) * np.cos(A), np.cos(D) * np.sin(A), np.sin(D)]); p = np.array([-np.sin(A), np.cos(A), 0]); q = np.array([-np.sin(D) * np.cos(A), -np.sin(D) * np.sin(A), np.cos(D)]); return AG @ r * d + SX, AG @ (r * rv + 4.740470464 * d / 1000 * (p * pmra + q * pmdec)) * KM + SV
CL = {"Hyades": ("Melotte_25", 650., 650., 5.), "Praesepe": ("NGC_2632", 700., 1000., 5.), "ComaBer": ("Melotte_111", 700., 400., 4.5), "NGC752": ("NGC_752", 700., 750., 5.), "COINGaia13": ("COIN-Gaia_13", 250., 300., 4.5),
      "NGC6633": ("NGC_6633", 500., 1000., 5.), "Ruprecht147": ("Ruprecht_147", 700., 650., 5.), "Alessi9": ("Alessi_9", 400., 400., 4.5), "Stock2": ("Stock_2", 300., 3500., 6.), "Alessi3": ("Alessi_3", 600., 400., 4.5), "Collinder350": ("Collinder_350", 250., 450., 4.5), "Alessi96": ("Alessi_96", 210., 350., 4.5)}   # catalogue name, time followed (age, at most 700 Myr: older escapers are farther than 200 pc), starting mass, half-mass radius
def cat(n): h = pd.read_parquet("data/clusters/r12/hr24.parquet").set_index("Name").loc[CL[n][0]]; return now(l=h.GLON, b=h.GLAT, d=h.dist50, pmra=h.pmRA, pmdec=h.pmDE, rv=h.RV)
def masses(M, rng):
    """Kroupa mass function 0.1 to 2.5 Msun"""
    o = []; s = 0.
    g = np.geomspace(.1, 2.5, 4000); f = np.where(g < .5, g**-1.3, .5 * g**-2.3); c = np.cumsum(f * np.gradient(g)); c /= c[-1]
    while s < M: z = np.interp(rng.random(), c, g); o.append(z); s += z
    return np.array(o)
def plummer(m, rh, rng, boost=1.):
    n = len(m); a = rh / 1.305; M = m.sum(); u = lambda: (lambda d: d / np.linalg.norm(d, axis=1)[:, None])(rng.normal(size=(n, 3))); r = a / np.sqrt((rng.random(n) * .95)**(-2 / 3) - 1); q = []
    while len(q) < n:
        z, y = rng.random(), rng.random() * .1
        if y < z * z * (1 - z * z)**3.5: q.append(z)
    v = np.array(q) * np.sqrt(2 * G * M / np.sqrt(r * r + a * a)) * np.sqrt(boost); x, v = u() * r[:, None], u() * v[:, None]; return x - (m[:, None] * x).sum(0) / M, v - (m[:, None] * v).sum(0) / M
def make(n, law, seed, M0=None, rh=None, tag=""):
    f = "data/clusters/r12/nb/%s%s_%s_%03d.npz" % (n, tag, law, seed)
    if os.path.exists(f): return
    rng = np.random.default_rng(seed * 100 + 7)
    if n == "control": T, flat, e2 = 1000., 225 * KM, (.005 if tag == "fine" else .02)**2; m = np.full(400, .5); X, V = np.array([8300., 0, 0]), np.array([0, flat, 0]); x, v = plummer(m, 3.1 * 1.305, rng); x1, v1 = X, V                      # set-up of 2411.13675
    else: _, T, m0, r0 = CL[n]; flat, e2 = 0., .05**2; m = masses(M0 or m0, rng); x1, v1 = cat(n); X, V = orbit(x1, v1, -T); x, v = plummer(m, rh or r0, rng, 1.17 if law == "mond" else 1.)
    x += X; v += V; c, vc = X.copy(), V.copy(); t = time.time(); K = int(round(T / 50)); S = []
    for i in range(K):
        evolve(x, v, m, c, vc, T / K, .004 if tag == "fine" else .03, law == "mond", e2, flat); u = c.copy(); [center(x, m, u, len(m)) for _ in range(2)]; S.append(np.c_[x - u, v - vc, np.tile(np.r_[u, vc], (len(m), 1))[:, :6]].astype("f4"))
    c = u; d = np.linalg.norm(x - c, axis=1); k = d < 10; np.savez_compressed(f, x=x, v=v, m=m, c=c, vc=np.median(v[d < 5], 0) if (d < 5).sum() > 5 else vc, target=np.r_[x1, v1], snap=np.array(S), dt=T / K); print("%s%s %s %d: stars %d, %.0f -> %.0f Msun within 10 pc (%d stars), %.0f pc from the place today, %.0f s" % (n, tag, law, seed, len(m), m.sum(), m[k].sum(), k.sum(), np.linalg.norm(c - x1), time.time() - t), flush=True)
if __name__ == "__main__": make(sys.argv[1], sys.argv[2], int(sys.argv[3]), *(float(z) for z in sys.argv[4:6]), *sys.argv[6:7])
