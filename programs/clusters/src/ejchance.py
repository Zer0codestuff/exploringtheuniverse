"""Round 7, T3 for J0731+3717: how many of the 943 fast halo stars (V_GSR > 400 km/s, within 5 kpc) come within the tidal radius of ANY globular cluster in 250 Myr by chance?
Halo as in the paper (Gaussian velocity ellipsoid 150.57, 115.67, 86.67 km/s, mean rotation 35.53), positions in 5 kpc weighted with r^-3. No star here comes from a cluster. Errors of the observed stars are not added (they only blur)."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 5); n = 30000; T, dt = 250, .1
R0, z0 = 8.178, .025; X = rng.uniform(-5, 5, (3, n * 40)); r = np.sqrt((X**2).sum(0)); x = X + np.array([-R0, 0, z0])[:, None]; w = np.maximum(np.sqrt((x**2).sum(0)), 1.)**-3; k = (r < 5) & (rng.random(w.size) < w / w[r < 5].max()); x = x[:, k]
m = x.shape[1]; vR, vp, vz = 150.57 * rng.standard_normal((400, m)), 35.53 + 115.67 * rng.standard_normal((400, m)), 86.67 * rng.standard_normal((400, m)); fast = vR**2 + vp**2 + vz**2 > 400**2; j = fast.argmax(0); ok = fast.any(0); i = np.arange(m); vR, vp, vz = vR[j, i], vp[j, i], vz[j, i]
R = np.hypot(x[0], x[1]); c, s = x[0] / R, x[1] / R; S = np.array([x[0], x[1], x[2], vR * c + vp * s, vR * s - vp * c, vz])[:, ok][:, :n]; n = S.shape[1]; print("mock fast stars", n)
g = pd.read_parquet("data/clusters/gcorb.parquet"); g = g[g.rt.notna() & g.pmra.notna()].reset_index(drop=True); C = O.cart(g.ra.values, g.dec.values, g.D.values, g.pmra.values, g.pmdec.values, g.rv.values, "huang"); nc = len(g)
x, v, xc, vc = S[:3], S[3:], C[:3], C[3:]; best = np.full((nc, n), np.inf, "f4"); tb = np.zeros((nc, n), "f4"); A, Ac = O.acc(x, "gala"), O.acc(xc, "gala"); h = -dt; rt = g.rt.values / 1e3
for q in range(int(T / dt)):
    v = v + A * h / 2; x = x + v * O.K * h; A = O.acc(x, "gala"); v = v + A * h / 2; vc = vc + Ac * h / 2; xc = xc + vc * O.K * h; Ac = O.acc(xc, "gala"); vc = vc + Ac * h / 2
    if q % 2: continue       # every 0.2 Myr with straight relative motion between
    for a in range(nc):
        d = x - xc[:, a:a + 1]; near = np.flatnonzero((np.abs(d[0]) < .3) & (np.abs(d[1]) < .3) & (np.abs(d[2]) < .3))
        if len(near):
            d = d[:, near]; u = (v[:, near] - vc[:, a:a + 1]) * O.K; t = np.clip(-(d * u).sum(0) / (u * u).sum(0), -.11, .11); y = np.sqrt(((d + u * t)**2).sum(0)); l = y < best[a, near]; best[a, near[l]] = y[l]; tb[a, near[l]] = (q + 1) * h
hit = best < rt[:, None]; f = 943 / n; print("clusters", nc, "expected chance pairs inside rt for 943 stars: %.2f" % (hit.sum() * f), "with t < 30 Myr %.2f" % ((hit & (tb > -30)).sum() * f), "stars with one or more %.2f" % (hit.any(0).sum() * f)); k = g.index[g.name == "NGC_7078"][0]
print("M15 alone: per star %.2e (paper 1.24e-5), 943 stars %.4f" % (hit[k].mean(), hit[k].sum() * f)); g["exp"] = hit.sum(1) * f; print(g.sort_values("exp", ascending=False)[["name", "rt", "exp"]].head(12).to_string(index=False)); g[["name", "rt", "exp"]].to_csv("data/clusters/r7/chance_%s.csv" % (sys.argv[1] if len(sys.argv) > 1 else 5), index=False)
