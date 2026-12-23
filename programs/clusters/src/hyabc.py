"""Round 5 goal 1 (a): black hole or ordinary companion for every accelerating star. hyabc.py [test]"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import hybh as Y, hyacc as A, ocwdfit as F, store
G2 = 4 * np.pi ** 2; K = 4.740470463
def sims(n, M, m1, amin, amax, seed):
    """relative orbits: pull (AU/yr2) on the visible star projected, jerk parallel and perpendicular to the pull, velocity (km/s) parallel, perpendicular, radial"""
    g = np.random.default_rng(seed); a = np.exp(g.uniform(np.log(amin), np.log(amax), n)); e = np.minimum(np.sqrt(g.uniform(size=n)), .97); Ma = g.uniform(0, 2 * np.pi, n); E = Ma + e * np.sin(Ma)
    for _ in range(40): E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    Mt = M + m1; nn = 2 * np.pi * np.sqrt(Mt / a ** 3); b = np.sqrt(1 - e * e); r = a * (1 - e * np.cos(E)); x = np.stack([a * (np.cos(E) - e), a * b * np.sin(E)], 1); v = np.stack([-np.sin(E), b * np.cos(E)], 1) * (a * a * nn / r)[:, None]; f = (M / Mt); u = g.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; w = np.cross(u, g.normal(size=(n, 3))); w /= np.linalg.norm(w, axis=1)[:, None]
    X = x[:, :1] * u + x[:, 1:] * w; V = v[:, :1] * u + v[:, 1:] * w; r3 = (r ** -3)[:, None]; acc = -G2 * (Mt * f)[:, None] * X * r3 if np.ndim(Mt) else -G2 * M * X * r3; rv = (X * V).sum(1)[:, None]; MM = (Mt * f)[:, None] if np.ndim(Mt) else M; jk = -G2 * MM * (V * r3 - 3 * X * rv * (r ** -5)[:, None]); V1 = V * (f[:, None] if np.ndim(f) else f) * K
    p = np.hypot(acc[:, 0], acc[:, 1]); h = acc[:, :2] / p[:, None]; t = np.stack([-h[:, 1], h[:, 0]], 1); return np.c_[np.log(p), (jk[:, :2] * h).sum(1), (jk[:, :2] * t).sum(1), (V1[:, :2] * h).sum(1), (V1[:, :2] * t).sum(1), V1[:, 2]]
def like(S, o, s):                                                          # perpendicular parts may flip sign together (handedness is random)
    ok = np.isfinite(o); z = (S[:, ok] - o[ok]) / s[ok]; k = np.exp(-.5 * (z ** 2).sum(1)); return k.mean() / np.prod(s[ok]), (k.sum() ** 2 / max((k ** 2).sum(), 1e-300))
def obs(q):
    h = np.array([q.gx, q.gy]) / np.hypot(q.gx, q.gy); t = np.array([-h[1], h[0]]); j = np.array([q.jx, q.jy]) / q.plx; ej = np.hypot(q.j9 / max(q.sj9, .1), .0) / q.plx; big = q.sj9 > 4; v = np.array([q.vE, q.vN]); ev = .5; er = np.hypot(.5, 2 * q.radial_velocity_error) if np.isfinite(q.radial_velocity_error) else np.nan
    return np.array([np.log(q.au), j @ h, j @ t, v @ h, v @ t, -q.drv if False else q.drv]), np.array([max(.15, 1 / q.spull), max(ej, .15 * q.j9 / q.plx, .1 * q.au), max(ej, .15 * q.j9 / q.plx, .1 * q.au), ev, ev, er])
def ratio(q, n=1500000, M=10.):
    o, s = obs(q); g = np.random.default_rng(1); B = sims(n, M, q.m1, 2, 5000, 1); m = np.exp(g.uniform(np.log(.08), np.log(q.m1), n)); C = sims(n, m, q.m1, 1, 1000, 2); (lb, nb), (lc, nc) = like(B, o, s), like(C, o, s); return lb, lc, nb, nc
if __name__ == "__main__":
    if sys.argv[1:] == ["test"]:                                            # control: ordinary and black hole orbits drawn from the same recipe, with noise
        d = Y.table(); q0 = d[(d.r < 10) & (d.dv < 3) & d.acc].iloc[5]
        for nm, M in (("black hole", 10.), ("ordinary", .4)):
            S = sims(4000, M, .7, 5 if M < 1 else 10, 60 if M < 1 else 400, 9); S = S[(np.exp(S[:, 0]) * 21 > .05)][:60]; r = []; B = sims(1000000, 10., .7, 2, 5000, 1); g = np.random.default_rng(1); C = sims(1000000, np.exp(g.uniform(np.log(.08), np.log(.7), 1000000)), .7, 1, 1000, 2)
            for x in S: s = np.array([.15, max(.1 * np.exp(x[0]), .0003), max(.1 * np.exp(x[0]), .0003), .5, .5, .5]); y = x + s * g.normal(size=6) * [.5, .5, .5, .7, .7, .7]; r.append(np.log10((like(B, y, s)[0] + 1e-30) / (like(C, y, s)[0] + 1e-30)))
            r = np.array(r); print(nm, "n", len(r), "log10 ratio quantiles", np.percentile(r, [5, 25, 50, 75, 95]).round(1), "above 1:", (r > 1).mean().round(2), "below -1.3:", (r < -1.3).mean().round(2))
        raise SystemExit
    d = Y.table(); q = d[(d.r < 12) & d.acc].sort_values("au", ascending=False).reset_index(drop=True); R = []; print("accelerating stars", len(q), flush=True)
    for z in q.itertuples():
        dd, _ = store.load(z.file); e = A.epochs(dd, int(z.row)); o = dict(source_id=z.source_id)
        try: k = F.kep(*e, z.plx, 1.0, 1); o.update(kP=k["P"], keP=k["eP"], ke=k["e"], kA=k["A"], keA=k["eA"], kjit=k["jit"])
        except Exception as x: o["err"] = repr(x)[:60]
        lb, lc, nb, nc = ratio(z); o.update(lb=lb, lc=lc, nb=nb, nc=nc, lr=np.log10((lb + 1e-30) / (lc + 1e-30))); R.append(o)
    pd.DataFrame(R).merge(q, on="source_id").to_parquet(Y.D + "hyabc.parquet"); print("DONE", len(R))
