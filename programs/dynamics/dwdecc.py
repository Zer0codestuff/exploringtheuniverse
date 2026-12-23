"""Goal F, point 2 of the coordinator: are eccentric pairs lost or fitted as circular? For each of the 12 valley pairs: 40 orbits with the same period, size of the light-centre orbit and inclination distribution, put on the epochs of that star (its own orbit removed, signs of whole visits flipped), with e = 0, 0.1, 0.3, 0.5, 0.7, 0.8. The search is the blind one of dwdfit.py. dwdecc.py -> data/dynamics/dwd/ecc_inj.parquet"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dwdfit as F, dwdr2 as R; from dwdimg import data, curve; O = F.O; ES = (0., .1, .3, .5, .7, .8)
def one(a):
    i, P, e0, a0, k = a; g = np.random.default_rng(k); t, th, w, sg, X = data(i); s, c = np.sin(th), np.cos(th); W = 1 / np.hypot(sg, .03); best = None
    for f in np.arange(36) / 36 * 2 * np.pi:
        E = np.array([O.ecc_anom(2 * np.pi * x / P + f, e0) for x in t]); u, v = np.cos(E) - e0, np.sqrt(1 - e0**2) * np.sin(E); D = np.c_[X, c * u, s * u, c * v, s * v]; p = np.linalg.lstsq(D * W[:, None], w * W, rcond=None)[0]; r = w - D @ p; x2 = np.minimum((r * W)**2, 50).sum()
        if best is None or x2 < best[0]: best = (x2, r, p)
    r, p = best[1:]; vis = np.cumsum(np.r_[0, np.diff(t) > 2 / 365.25]); o = []
    for e in ES:
        for _ in range(4):
            ci, om, Om, ph = g.uniform(-1, 1), *g.uniform(0, 2 * np.pi, 3); TI = a0 * np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * ci, np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * ci, -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * ci, -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * ci])
            y = X @ p[:5] + r * g.choice([-1., 1.], vis[-1] + 1)[vis] + curve(t, s, c, P, e, ph, TI); q = F.search(t, s, c, y, sg, X); o.append(dict(source_id=i, Pi=P, a0i=a0, ei=e) | q)
    return o
if __name__ == "__main__":
    from multiprocessing import Pool; d = pd.read_parquet(F.D + "r2_0_16_16_17.parquet"); d = d[~d.red & d.a.between(.6, 2.8)]
    with Pool(2) as p: q = pd.DataFrame([y for x in p.imap_unordered(one, [(int(r.source_id), r.P, min(r.e, .1), r.a0, k) for r in d.itertuples() for k in range(10)]) for y in x])
    q["g"] = 16.; q["acc"] = R.accept(q) & ((q.P / q.Pi - 1).abs() < .05); q.to_parquet(F.D + "ecc_inj.parquet"); print(len(d), "stars"); print(q.groupby("ei").apply(lambda x: pd.Series(dict(n=len(x), accepted=x.acc.mean(), e16=x.e[x.acc].quantile(.16), e50=x.e[x.acc].median(), e84=x.e[x.acc].quantile(.84), below08=(x.e[x.acc] < .08).mean()))).round(3).to_string())
