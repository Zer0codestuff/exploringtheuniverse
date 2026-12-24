"""Goal G: calibration of the count of white dwarf companions. Companions are drawn first (white dwarf 0.6 +- 0.07; dwarf of uniform mass; pair of dwarfs of uniform total mass and ratio), their pull is computed with their light, then the same selection as in the data (0.45 to 1.1 Msun if dark).
The made-up mix has the shares measured in each period range; the counted share is compared with the true one, and the true share is changed until the count agrees with the data. python parsim.py A|B"""
import sys; V = sys.argv[1] if len(sys.argv) > 1 else "A"; sys.argv = ["x", V]; import numpy as np, pandas as pd, parshare as S, parjoint as J
D, F = S.D, S.F; g = np.random.default_rng(21); q = S.q
def sim(kind, n, lo=.45, hi=1.1):
    out = []; m = 0
    while m < n:
        t = q.iloc[g.integers(0, len(q), 4 * n)].reset_index(drop=True); t = t[t.MG.between(3.6, 6.2)].reset_index(drop=True); M1 = F.mlr.mass(t.MG.values); k = len(t)
        if kind == "dark": A = F.Apull(M1, g.normal(.6, .07, k).clip(.45, 1.1), 0.)
        else:
            if kind == "dwarf": rr = [g.uniform(.2, 1, k) * .97 * M1]
            else: tot = g.uniform(.3, 1.3, k); x = g.uniform(.3, 1, k); rr = [np.clip(tot / (1 + x), .1, .97 * M1), np.clip(tot * x / (1 + x), .1, None)]
            l = sum(10**(-.4 * (F.absmag(r)[:, 0] - t.MG.values)) for r in rr); A = F.Apull(M1, sum(rr), l); t = F.add_light(t, rr if len(rr) > 1 else rr[0], t.plx.values)
        t["MG"] = t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10; t["M1"] = F.mlr.mass(t.MG.values); t["A"] = A * (1 + .04 * g.standard_normal(k)); t["sA"] = .05 * t.A; t = t[t.A > .05]; t["m2"] = S.m2d(t.A.values, t.M1.values); t = t[t.m2.between(lo, hi) & t.M1.between(.8, 1.3)]; out.append(t); m += len(t)
    return pd.concat(out)[:n].reset_index(drop=True)
if __name__ == "__main__":
    N = 1500; X = {k: S.fam(sim(k, N)) for k in ("dark", "dwarf", "pair")}; H = None; u = pd.read_parquet(D + ("share_J.parquet" if V == "A" else "share_JB.parquet")); L = u[["L0", "Ls", "Lp", "Lw"]].values; re = u[["rs", "rp", "rw"]].values; gr = np.digitize(u.Py, J.EP) - 1; zo = (u.a > 1.2).astype(int).values + (u.a > 2.8).values; p, f, H = J.em(L, re, gr, zo, u.eccentricity.values)
    for k in X: a = F.share(X[k], n=0)[0]; print("alone:", k, "-> dark %.2f dwarf %.2f pair %.2f wd+dwarf %.2f" % tuple(a), flush=True)
    res = []
    for b in range(9):
        k = gr == b; fo = f[b]; z = np.bincount(zo[k]).argmax(); obs = np.r_[fo[0], fo[1], fo[2] + fo[3]]; tr = obs.copy()
        def count(tr, seed, n=6000):
            r = np.random.default_rng(seed); lb = r.choice(3, n, p=tr / tr.sum()); U = np.array([X[("dark", "dwarf", "pair")[i]][r.integers(N)] for i in lb]); eb = np.array([r.choice(len(J.EB) - 1, p=H[z, int(i > 0)]) for i in lb]); _, ff, _ = J.em(U[:, :4], U[:, 4:], np.zeros(n, int), np.full(n, 0), (J.EB[eb] + J.EB[eb + 1]) / 2, it=150, fe=H[z:z + 1]); c, d = F.share(U, n=0)[0], ff[0]; return np.r_[d[0], d[1], d[2] + d[3]], c[0]
        for it in range(8): c, _ = count(tr, it); tr = np.maximum(tr + .8 * (obs - c), 1e-3); tr /= tr.sum()
        c, cl = count(tr, 99); fin = np.mean([count(tr, 100 + j)[0][0] for j in range(3)]); n = k.sum(); s = np.sqrt(p[k] @ (1 - p[k]) + p[k].sum()) / n; res.append(dict(P0=J.EP[b], P1=J.EP[b + 1], n=n, counted=obs[0], true=tr[0], recount=fin, light_alone_data=u.p_light[k].mean(), light_alone_sim=cl, err=s)); print({a: round(float(x), 3) for a, x in res[-1].items()}, flush=True)
    r = pd.DataFrame(res); r.to_csv(D + f"calib_{V}.csv", index=False); print("total counted %.0f, corrected %.0f" % ((r.n * r.counted).sum(), (r.n * r.true).sum()))
