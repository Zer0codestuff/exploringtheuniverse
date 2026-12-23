"""Round 7, T3 and T4 with real stars: all DR4 stars of the fast sample against 165 clusters, 250 Myr into the past and into the future. arg: vmin (400), model"""
import sys, re, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
D = "data/clusters/r7/"; vmin = float(sys.argv[1]) if len(sys.argv) > 1 else 400; mod = sys.argv[2] if len(sys.argv) > 2 else "gala"; T, dt = 250, .1
f = pd.read_parquet(D + "fast.parquet"); f = f[(f.vgsr > vmin) & (f.radial_velocity_error < 3) & (4.7405 * np.hypot(f.pmra, f.pmdec) / f.plx > 100)].reset_index(drop=True); g = pd.read_parquet("data/clusters/gcorb.parquet"); g = g[g.rt.notna() & g.pmra.notna()].reset_index(drop=True)
g["ad"] = 0.; ang = np.array([np.degrees(np.arccos(np.clip(np.sin(np.radians(f.dec)) * np.sin(np.radians(q.dec)) + np.cos(np.radians(f.dec)) * np.cos(np.radians(q.dec)) * np.cos(np.radians(f.ra - q.ra)), -1, 1))) for q in g.itertuples()])
C0 = O.cart(g.ra.values, g.dec.values, g.D.values, g.pmra.values, g.pmdec.values, g.rv.values, "huang"); S0 = O.cart(f.ra.values, f.dec.values, 1 / f.plx.values, f.pmra.values, f.pmdec.values, f.radial_velocity.values, "huang"); n, nc = len(f), len(g); rt = g.rt.values / 1e3; print("stars", n, "clusters", nc, mod)
def moved(rot, mir):
    """clusters turned by rot degrees about the Galactic axis, mirrored in z if mir"""
    c, s = np.cos(np.radians(rot)), np.sin(np.radians(rot)); R = np.array([[c, -s, 0], [s, c, 0], [0, 0, -1. if mir else 1.]]); return np.concatenate([R @ C0[:3], R @ C0[3:]])
def pairs(sgn, C1=C0):
    x, v, xc, vc = S0[:3].copy(), S0[3:].copy(), C1[:3].copy(), C1[3:].copy(); best = np.full((nc, n), np.inf, "f4"); tb = np.zeros((nc, n), "f4"); vb = np.zeros((nc, n), "f4"); h = sgn * dt; A, Ac = O.acc(x, mod), O.acc(xc, mod)
    for q in range(int(T / dt)):
        v = v + A * h / 2; x = x + v * O.K * h; A = O.acc(x, mod); v = v + A * h / 2; vc = vc + Ac * h / 2; xc = xc + vc * O.K * h; Ac = O.acc(xc, mod); vc = vc + Ac * h / 2
        if q % 2: continue
        for a in range(nc):
            d = x - xc[:, a:a + 1]; m = np.flatnonzero((np.abs(d[0]) < .35) & (np.abs(d[1]) < .35) & (np.abs(d[2]) < .35))
            if len(m):
                d = d[:, m]; u = (v[:, m] - vc[:, a:a + 1]); w = u * O.K; t = np.clip(-(d * w).sum(0) / (w * w).sum(0), -.11, .11); y = np.sqrt(((d + w * t)**2).sum(0)); l = y < best[a, m]; best[a, m[l]] = y[l]; tb[a, m[l]] = (q + 1) * h; vb[a, m[l]] = np.sqrt((u**2).sum(0))[l]
    i, j = np.nonzero(best < rt[:, None]); r = pd.DataFrame(dict(cluster=g.name.values[i], source_id=f.source_id.values[j], miss=best[i, j] * 1e3, rt=g.rt.values[i], t=tb[i, j], vrel=vb[i, j], ang=ang[i, j], G=f.phot_g_mean_mag.values[j], plx=f.plx.values[j], eplx=f.parallax_error.values[j], vgsr=f.vgsr.values[j])); return r[(r.vrel > 100)]    # slow pairs are members
J = [(0, 0)] + [(r, m) for r in (0, 6, -6, 12, -12, 18, -18) for m in (0, 1) if (r, m) != (0, 0)]
if len(sys.argv) > 3: J = J[int(sys.argv[3])::2]
for rot, mir in J:
    for s, l in ((-1, "past"), (1, "future")):
        r = pairs(s, moved(rot, mir)); r["rot"], r["mir"] = rot, mir
        r.to_parquet(D + f"pairs_{l}_{int(vmin)}_{mod}_{rot}_{mir}.parquet"); print(rot, mir, l, "pairs", len(r), "|t|<30:", (r.t.abs() < 30).sum(), "miss<rt/2:", (r.miss < r.rt / 2).sum(), r.cluster.value_counts().head(4).to_dict(), flush=True)
