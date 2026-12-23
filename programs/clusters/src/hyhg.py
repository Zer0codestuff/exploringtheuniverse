"""Round 5 goal 1 (a): black hole against ordinary companion with the Hipparcos-Gaia motion difference added (8 numbers per star). hyhg.py [test]"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import hyabc as A, hylim as L
G2, K = L.G2, L.K
def sims(n, M, m1, amin, amax, seed):
    g = np.random.default_rng(seed); a = np.exp(g.uniform(np.log(amin), np.log(amax), n)); e = np.minimum(np.sqrt(g.uniform(size=n)), .97); M0 = g.uniform(0, 2 * np.pi, n); Mt = M + m1; w = 2 * np.pi * np.sqrt(Mt / a ** 3); b = np.sqrt(1 - e * e); f = M / Mt; u = g.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; q = np.cross(u, g.normal(size=(n, 3))); q /= np.linalg.norm(q, axis=1)[:, None]
    def at(t):
        m = (M0 + w * t) % (2 * np.pi); E = m + e * np.sin(m)
        for _ in range(30): E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
        r = a * (1 - e * np.cos(E)); return (a * (np.cos(E) - e))[:, None] * u + (a * b * np.sin(E))[:, None] * q, (-a * a * w / r * np.sin(E))[:, None] * u + (a * a * w / r * b * np.cos(E))[:, None] * q, r[:, None]
    x, v, r = at(0.); k = (G2 * Mt * f)[:, None] if np.ndim(Mt) else G2 * M; F = f[:, None] if np.ndim(f) else f; acc = -k * x / r ** 3; jk = -k * (v / r ** 3 - 3 * x * (x * v).sum(1)[:, None] / r ** 5); xa, va, _ = at(-1.5); xb = at(-26.25)[0]; hg = F * (va - (xa - xb) / 24.75); V = F * v * K
    p = np.hypot(acc[:, 0], acc[:, 1]); h = acc[:, :2] / p[:, None]; t = np.stack([-h[:, 1], h[:, 0]], 1); d = lambda y: ((y[:, :2] * h).sum(1), (y[:, :2] * t).sum(1)); return np.stack([np.log(p), *d(jk), *d(V), V[:, 2], *d(hg)], 1)
def like(S, o, s): ok = np.isfinite(o); z = (S[:, ok] - o[ok]) / s[ok]; k = np.exp(-.5 * (z ** 2).sum(1)); return k.sum(), k.sum() ** 2 / max((k ** 2).sum(), 1e-300)
def obs(z):
    o, s = A.obs(z); h = np.array([z.gx, z.gy]) / np.hypot(z.gx, z.gy); t = np.array([-h[1], h[0]]); D = np.array([z.dra, z.dde]) / z.plx; e = max(z.edmu, .1 * z.dmu) / z.plx; return np.r_[o, D @ h, D @ t], np.r_[s, e, e]
def lr(o, s, m1, N=6, n=800000):
    B = C = nb = nc = 0.
    for k in range(N): g = np.random.default_rng(100 + k); x = like(sims(n, 10., m1, 2, 5000, 10 + k), o, s); y = like(sims(n, np.exp(g.uniform(np.log(.08), np.log(m1), n)), m1, 1, 1000, 50 + k), o, s); B += x[0]; nb += x[1]; C += y[0]; nc += y[1]
    return np.log10((B + 1e-12) / (C + 1e-12)), nb, nc
if __name__ == "__main__":
    if sys.argv[1:] == ["test"]:
        for nm, M in (("black hole", 10.), ("ordinary", .4)):
            S = sims(4000, M, 1., 5 if M < 1 else 10, 60 if M < 1 else 400, 9); S = S[np.exp(S[:, 0]) * 21 > .05][:25]; g = np.random.default_rng(5); R = []
            for x in S: p = np.exp(x[0]); hd = np.hypot(x[6], x[7]); s = np.array([.15, max(.1 * p, 3e-4), max(.1 * p, 3e-4), .5, .5, .5, max(.1 * hd, .003), max(.1 * hd, .003)]); R.append(lr(x + s * g.normal(size=8) * .6, s, 1., 2)[0])
            R = np.array(R); print(nm, len(R), "quantiles", np.percentile(R, [5, 25, 50, 75, 95]).round(1), "above 1", (R > 1).mean(), "below -1.3", (R < -1.3).mean())
        raise SystemExit
    h = L.hgca(); h["dra"], h["dde"] = h.pmRA - h.pmRAhg, h.pmDE - h.pmDEhg; d = pd.read_parquet("data/clusters/r5/hyabc.parquet"); d = d[(d.dv < 3) & (d.r < 12)].merge(h[["source_id", "HIP", "dra", "dde", "dmu", "edmu", "chi2"]], on="source_id"); R = []
    for z in d.itertuples(): o, s = obs(z); r = lr(o, s, z.m1); R.append((z.source_id, z.HIP, z.g, z.dmu, z.pull * 12.4, z.lr, *r, isinstance(z.solution_type, str)))
    R = pd.DataFrame(R, columns="source_id HIP g dmu pull_x_12 lr_old lr_new nb nc orbit".split()); R.to_parquet("data/clusters/r5/hyhg.parquet"); print("stars", len(R), "excluded old/new", (R.lr_old < -1.3).sum(), (R.lr_new < -1.3).sum()); print(R.sort_values("lr_new", ascending=False).head(14).round(2).to_string())
