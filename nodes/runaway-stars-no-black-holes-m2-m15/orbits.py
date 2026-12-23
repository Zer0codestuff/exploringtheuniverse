"""Orbits in a static Galaxy and the two searches of this node. Units kpc, km/s, Myr; angles in degrees."""
import numpy as np, pandas as pd
G, K, k = 4.30091e-6, 1.0227122e-3, 4.740470464            # kpc (km/s)^2 / Msun; km/s in kpc/Myr; km/s per (kpc mas/yr)
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])
SUN = dict(paper=(8.178, .025, 7.01, 230.13, 4.95), new=(8.178, .0208, 11.1, 248.5, 7.25))   # R0, z0, U, V, W
HALO = dict(standard=(5.4e11, 15.62), heavy=(8.2e11, 19.))
def acc(x, m="standard"):
    """bulge and nucleus (Hernquist), halo (NFW), disc (Miyamoto-Nagai); km/s per Myr"""
    M, a = HALO[m]; r = np.sqrt((x**2).sum(0)) + 1e-6; f = G * 5e9 / (r * (r + 1)**2) + G * 1.71e9 / (r * (r + .07)**2) + G * M * (np.log1p(r / a) - r / (r + a)) / r**3
    zb = np.sqrt(x[2]**2 + .28**2); D = (x[0]**2 + x[1]**2 + (3 + zb)**2)**1.5; A = -f * x; A[:2] -= G * 6.8e10 / D * x[:2]; A[2] -= G * 6.8e10 / D * x[2] * (3 + zb) / zb; return A * K
def cart(ra, de, d, pmra, pmde, rv, sun="new"):
    R0, z0, U, V, W = SUN[sun]; a, e = np.radians(ra), np.radians(de); o = np.ones(np.broadcast(ra, de, d, pmra, pmde, rv).shape)
    r = np.array([np.cos(e) * np.cos(a) * o, np.cos(e) * np.sin(a) * o, np.sin(e) * o]); p = np.array([-np.sin(a) * o, np.cos(a) * o, 0 * o]); q = np.array([-np.sin(e) * np.cos(a) * o, -np.sin(e) * np.sin(a) * o, np.cos(e) * o])
    return np.concatenate([AG @ (r * d) + np.array([-R0, 0, z0])[:, None], AG @ (r * rv + k * d * (p * pmra + q * pmde)) + np.array([U, V, W])[:, None]])
def step(x, v, A, h, m): v = v + A * h / 2; x = x + v * K * h; A = acc(x, m); return x, v + A * h / 2, A
def closest(s, c, T, dt=.05, m="standard"):
    """closest approach of star draws s to cluster draws c during the last T Myr: pc, Myr, km/s"""
    x, v, xc, vc = s[:3].copy(), s[3:].copy(), c[:3].copy(), c[3:].copy(); A, C = acc(x, m), acc(xc, m); n = x.shape[1]; best = np.full(n, 1e9); tb = np.zeros(n); vb = np.zeros(n)
    for i in range(int(T / dt) + 1):
        d, u = x - xc, v - vc; t = np.clip(-(d * u).sum(0) / (u * u).sum(0) / K, -dt / 2, dt / 2); q = np.sqrt(((d + u * K * t)**2).sum(0)); l = q < best; best[l] = q[l]; tb[l] = (-i * dt + t)[l]; vb[l] = np.sqrt((u**2).sum(0))[l]
        x, v, A = step(x, v, A, -dt, m); xc, vc, C = step(xc, vc, C, -dt, m)
    return best * 1e3, tb, vb
# ---- search 1: one cluster, giants with poor distances (the search of the M2 paper)
M2 = dict(ra=323.36258, dec=-.82325, D=11.69, pm=(3.473, -2.166), rv=-3.78, rt=110.8)
def near_m2(d, ra0, de0, sgn=-1):
    """stars within 6 deg, |velocity difference| > 50 km/s, path within 32.6 arcmin in 10 Myr, and a distance allowed by the parallax (3 sigma, errors times 1.3) that brings them inside the tidal radius. sgn -1 past, +1 future"""
    x = (d.ra.values - ra0) * np.cos(np.radians(de0)) * 60; y = (d.dec.values - de0) * 60; r = np.hypot(x, y); u, v = (d.pmra.values - M2["pm"][0]) * 1e3 / 60, (d.pmdec.values - M2["pm"][1]) * 1e3 / 60; dv = d.radial_velocity.values - M2["rv"]; lim = (-10, 0) if sgn < 0 else (0, 10)
    t = np.clip(-(x * u + y * v) / (u * u + v * v), *lim); g = (r > 32.6) & (r < 360) & (abs(dv) > 50) & (np.hypot(x + u * t, y + v * t) < 32.6); e = d[g]; n = len(e); q = np.full(n, np.inf); db = np.ones(n); vb = np.zeros(n); tb = np.zeros(n); c = cart(ra0, de0, np.array([M2["D"]]), *M2["pm"], M2["rv"])
    for ds in np.arange(6, 18, .1):
        ok = abs(1 / ds - e.plx.values) < 3.9 * e.parallax_error.values; S = cart(e.ra.values, e.dec.values, np.full(n, ds), e.pmra.values, e.pmdec.values, e.radial_velocity.values) - c; X, V = S[:3], S[3:] * K; t = np.clip(-(X * V).sum(0) / (V * V).sum(0), *lim); w = np.sqrt(((X + V * t)**2).sum(0)) * 1e3; h = ok & (w < q)
        q[h] = w[h]; db[h] = ds; tb[h] = t[h]; vb[h] = np.sqrt((V[:, h]**2).sum(0)) / K
    e = e.assign(miss=q, dist=db, vrel=vb, t=tb, dv=dv[g]); return e[e.miss < M2["rt"]]
def fakes_m2():
    for rad in (2., 3., 4., 5.):
        for j in range(int(rad * 4)): p = 2 * np.pi * (j + .5 * (rad % 2)) / int(rad * 4); yield M2["ra"] + rad * np.cos(p) / np.cos(np.radians(M2["dec"])), M2["dec"] + rad * np.sin(p)
# ---- search 2: all clusters, fast stars with good distances (the search of the M15 paper)
def turn(C, rot, mir): c, s = np.cos(np.radians(rot)), np.sin(np.radians(rot)); R = np.array([[c, -s, 0], [s, c, 0], [0, 0, -1. if mir else 1.]]); return np.concatenate([R @ C[:3], R @ C[3:]])
def all_clusters(f, g, sets, m="standard", T=250, dt=.1):
    """pairs of a fast star and a cluster inside its tidal radius in the last T Myr, for each (turn, mirror) of the cluster system; pairs slower than 100 km/s are members"""
    from scipy.spatial import cKDTree
    C0 = cart(g.ra.values, g.dec.values, g.D.values, g.pmra.values, g.pmdec.values, g.rv.values, "paper"); S = cart(f.ra.values, f.dec.values, 1 / f.plx.values, f.pmra.values, f.pmdec.values, f.radial_velocity.values, "paper"); C = np.stack([turn(C0, *j) for j in sets]).transpose(1, 0, 2).reshape(6, -1); nc = len(g); rt = g.rt.values / 1e3; best = {}
    x, v, xc, vc = S[:3].copy(), S[3:].copy(), C[:3].copy(), C[3:].copy(); A, B = acc(x, m), acc(xc, m)
    for i in range(int(T / dt)):
        x, v, A = step(x, v, A, -dt, m); xc, vc, B = step(xc, vc, B, -dt, m)
        if i % 2: continue
        for a, h in enumerate(cKDTree(x.T).query_ball_point(xc.T, .35)):
            if not h: continue
            h = np.array(h); d = x[:, h] - xc[:, a:a + 1]; u = v[:, h] - vc[:, a:a + 1]; w = u * K; t = np.clip(-(d * w).sum(0) / (w * w).sum(0), -.11, .11); y = np.sqrt(((d + w * t)**2).sum(0)); z = np.sqrt((u**2).sum(0))
            for b, yy, zz in zip(h, y, z):
                if yy < rt[a % nc] and zz > 100 and yy < best.get((a, b), (9,))[0]: best[a, b] = (yy, -(i + 1) * dt, zz)
    return pd.DataFrame([dict(turn=sets[a // nc][0], mirror=sets[a // nc][1], cluster=g.name[a % nc], source_id=f.source_id.values[b], miss=y * 1e3, rt=g.rt[a % nc], t=t, vrel=z) for (a, b), (y, t, z) in best.items()], columns="turn mirror cluster source_id miss rt t vrel".split())
SETS = [(s * a, (i + (s > 0)) % 2) for i, a in enumerate(range(4, 30, 4)) for s in (1, -1)] + [(s * a, (i + (s < 0)) % 2) for i, a in enumerate(range(4, 30, 4)) for s in (1, -1)]
