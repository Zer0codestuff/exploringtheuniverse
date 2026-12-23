"""Round 7: chance rate by distance with 28 fake cluster sets (turned by 4 to 28 deg, both senses, half of them mirrored in z). Past only. V_GSR > 350. arg: 0/1 (half). -> data/clusters/r7/near_<k>.parquet"""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
D = "data/clusters/r7/"; k = int(sys.argv[1]); MO = sys.argv[2] if len(sys.argv) > 2 else "gala"; f = pd.read_parquet(D + "fast.parquet"); f = f[(f.vgsr > 350) & (f.radial_velocity_error < 3) & (4.7405 * np.hypot(f.pmra, f.pmdec) / f.plx > 100)].reset_index(drop=True); g = pd.read_parquet("data/clusters/gcorb.parquet"); g = g[g.rt.notna() & g.pmra.notna()].reset_index(drop=True); f[["source_id", "plx", "vgsr"]].to_parquet(D + "near_stars.parquet")
C0 = O.cart(g.ra.values, g.dec.values, g.D.values, g.pmra.values, g.pmdec.values, g.rv.values, "huang"); S0 = O.cart(f.ra.values, f.dec.values, 1 / f.plx.values, f.pmra.values, f.pmdec.values, f.radial_velocity.values, "huang"); n, nc = len(f), len(g); rt = g.rt.values / 1e3; dt = -.1; print("stars", n, flush=True)
J = [(s * a, (i + (s > 0)) % 2) for i, a in enumerate(range(4, 30, 4)) for s in (1, -1)] + [(s * a, (i + (s < 0)) % 2) for i, a in enumerate(range(4, 30, 4)) for s in (1, -1)]; J = J[k::2]
def turned(rot, mir): c, s = np.cos(np.radians(rot)), np.sin(np.radians(rot)); R = np.array([[c, -s, 0], [s, c, 0], [0, 0, -1. if mir else 1.]]); return np.concatenate([R @ C0[:3], R @ C0[3:]])
CC = np.stack([turned(*j) for j in J]); C = CC.transpose(1, 0, 2).reshape(6, -1); x, v, xc, vc = S0[:3].copy(), S0[3:].copy(), C[:3].copy(), C[3:].copy(); A, Ac = O.acc(x, MO), O.acc(xc, MO); best = {}
from scipy.spatial import cKDTree
for q in range(2500):
    v = v + A * dt / 2; x = x + v * O.K * dt; A = O.acc(x, MO); v = v + A * dt / 2; vc = vc + Ac * dt / 2; xc = xc + vc * O.K * dt; Ac = O.acc(xc, MO); vc = vc + Ac * dt / 2
    if q % 2: continue
    T = cKDTree(x.T).query_ball_point(xc.T, .35)
    for a, m in enumerate(T):
        if m:
            m = np.array(m); d = x[:, m] - xc[:, a:a + 1]; u = v[:, m] - vc[:, a:a + 1]; w = u * O.K; t = np.clip(-(d * w).sum(0) / (w * w).sum(0), -.11, .11); y = np.sqrt(((d + w * t)**2).sum(0)); vr = np.sqrt((u**2).sum(0))
            for b, yy, vv in zip(m, y, vr):
                if yy < rt[a % nc] and vv > 100 and yy < best.get((a, b), (9,))[0]: best[a, b] = (yy, (q + 1) * dt, vv)
pd.DataFrame([dict(rot=J[a // nc][0], mir=J[a // nc][1], cluster=g.name[a % nc], source_id=f.source_id[b], miss=y * 1e3, rt=g.rt[a % nc], t=t, vrel=vv) for (a, b), (y, t, vv) in best.items()]).to_parquet(D + f"near_{k}{"" if MO == "gala" else MO}.parquet"); print("DONE", len(J), len(best))
