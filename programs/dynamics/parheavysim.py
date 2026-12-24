"""Goal G: leak calibration of the light test made new for hosts of M_G 1.2 to 3.2, then their parent separations against those of the 1.1 Msun hosts, and the partner share against the birth-rate model (R_heavy.csv). -> heavysim.out"""
import sys; sys.argv = ["x", "A"]; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parshare as S, parjoint as J, parfinal as PF; from scipy.stats import chi2
F = S.F; D = "data/dynamics/par/"; HV = D + "heavy/"; g = np.random.default_rng(31); q = S.prep(pd.read_parquet(HV + "quiet_light.parquet")); q["MG"] = q.phot_g_mean_mag + 5 * np.log10(q.plx) - 10; q = q[S.usable(q)].sample(frac=1, random_state=4).reset_index(drop=True); n = int(.7 * len(q)); F.LO = np.array([-.1, .8, -1.2, 0]); S.Z = F.Zero(q[:n]); q = q[n:].reset_index(drop=True)
def sim(kind, N):
    out = []; m = 0
    while m < N:
        t = q.iloc[g.integers(0, len(q), 4 * N)].reset_index(drop=True); M1 = F.mlr.mass(t.MG.values); k = len(t)
        if kind == "dark": A = F.Apull(M1, g.normal(.62, .08, k).clip(.45, 1.1), 0.)
        else:
            if kind == "dwarf": rr = [g.uniform(.2, 1, k) * .97 * M1]
            else: tot = g.uniform(.3, 1.8, k); x = g.uniform(.3, 1, k); rr = [np.clip(tot / (1 + x), .1, .97 * M1), np.clip(tot * x / (1 + x), .1, None)]
            l = sum(10**(-.4 * (F.absmag(r)[:, 0] - t.MG.values)) for r in rr); A = F.Apull(M1, sum(rr), l); t = F.add_light(t, rr if len(rr) > 1 else rr[0], t.plx.values)
        t["MG"] = t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10; t["M1"] = F.mlr.mass(t.MG.values); t["A"] = A * (1 + .04 * g.standard_normal(k)); t["sA"] = .05 * t.A; t = t[t.A > .05]; t["m2"] = S.m2d(t.A.values, t.M1.values); t = t[t.m2.between(.45, 1.1) & t.MG.between(1.2, 3.2)]; out.append(t); m += len(t)
    return pd.concat(out)[:N].reset_index(drop=True)
X = {k: S.fam(sim(k, 1200)) for k in ("dark", "dwarf", "pair")}
for k in X: print("alone:", k, F.share(X[k], n=0)[0].round(2), flush=True)
c = pd.read_parquet(HV + "share.parquet"); U = S.fam(c); GE = np.array([0, .35, .85, 1.7, 2.8, 99]); gr = np.digitize(c.a, GE[1:-1]); zo = (c.a > 1.2).astype(int).values; p, f, H = J.em(U[:, :4], U[:, 4:], gr, zo, c.eccentricity.values); cf = np.ones(5); er = np.zeros(5); print("e < 0.15 share, dark", H[:, 0, :4].sum(1).round(2), "rest", H[:, 1, :4].sum(1).round(2))
def count(tr, z, seed, n):
    r = np.random.default_rng(seed); lb = r.choice(3, n, p=tr / tr.sum()); V = np.array([X[("dark", "dwarf", "pair")[i]][r.integers(1200)] for i in lb]); eb = np.array([r.choice(len(J.EB) - 1, p=H[z, int(i > 0)]) for i in lb]); _, ff, _ = J.em(V[:, :4], V[:, 4:], np.zeros(n, int), np.zeros(n, int), (J.EB[eb] + J.EB[eb + 1]) / 2, it=150, fe=H[z:z + 1]); d = ff[0]; return np.r_[d[0], d[1], d[2] + d[3]]
for b in range(5):
    k = gr == b; z = int(np.bincount(zo[k]).argmax()); obs = np.r_[f[b, 0], f[b, 1], f[b, 2] + f[b, 3]]; tr = obs.copy()
    for it in range(8): tr = np.maximum(tr + .8 * (obs - count(tr, z, it, 5000)), 1e-3); tr /= tr.sum()
    sc = np.std([count(tr, z, 50 + j, k.sum())[0] for j in range(25)]); cf[b] = tr[0] / obs[0]; er[b] = sc / max(obs[0], 1e-3); print("a %.2f to %.2f: %d orbits, counted %.3f, corrected %.3f, scatter of the count %.3f" % (GE[b], GE[b + 1], k.sum(), obs[0], tr[0], sc), flush=True)
c["w"] = p * cf[gr] / c.usable.shape[0] * len(c) / .94; c.to_parquet(HV + "share_cal.parquet"); A = np.array([.1, .35, .6, .85, 1.2, 1.7, 2.8, 4., 5.1]); NH = 16299; u, N0 = PF.parents("A")
def hs(d, extra): n = np.histogram(d.a, A, weights=d.w)[0]; e = np.sqrt(np.histogram(d.a, A, weights=d.w**2)[0] + .3 + (extra * n)**2); return n, e
n1, e1 = hs(c, 0); e1 = np.hypot(e1, er[np.digitize(np.sqrt(A[1:] * A[:-1]), GE[1:-1])] * n1); n0, e0 = hs(u, .08); r1, r0, s1, s0 = n1 / NH, n0 / N0, e1 / NH, e0 / N0; k = 1.
for _ in range(30): V = s1**2 + k**2 * s0**2; k = (r1 * r0 / V).sum() / (r0**2 / V).sum()
x2 = ((r1 - k * r0)**2 / V).sum(); print("bins", A, "\nper 10,000 hosts: heavy", (1e4 * r1).round(1), "+-", (1e4 * s1).round(1), "\n       1.1 Msun", (1e4 * r0).round(1), "+-", (1e4 * s0).round(1)); print("share ratio heavy / 1.1 Msun: %.2f; shape chi2 %.1f for 7, p = %.3f" % (k, x2, chi2.sf(x2, 7)))
R = pd.read_csv(D + "R_heavy.csv"); z = R.sort_values("share_ratio"); print("birth-rate model expects the ratio", np.interp([.025, .16, .5, .84, .975], np.cumsum(z.w) / z.w.sum(), z.share_ratio).round(2)); fr = lambda n: n[:3].sum() / n.sum(); print("share of the parents inside 0.85 AU: heavy %.3f, 1.1 Msun %.3f" % (fr(n1), fr(n0)))
