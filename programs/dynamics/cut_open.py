"""Goal K, FROZEN opening: stripped against ordinary white dwarfs beside red dwarfs of 0.30 to 0.48. Nothing here uses light to decide what a companion is; the pull does. -> data/dynamics/cut/open.csv, open.parquet"""
import cut_md as C, joblib; from cut_md import *; from scipy.stats import gamma
g = np.random.default_rng(11); q = pd.read_parquet(D + "md_quiet.parquet"); q["azero_gspphot"] = 0.; p = joblib.load(D + "blue.joblib"); m, e = F.clean(q); rq = blue(p, m, q.parallax.values); mq = mann(m[:, 5] + 5 * np.log10(q.parallax.values) - 10); d = C.hosts(); m, e = F.clean(d); d["blue"] = blue(p, m, d.parallax.values); d = d[d.base].copy(); d["S"] = s38(d); d = d[(d.S > S0) & (d.m1 < .60)]; d = C.add_m2(d); d["wl"] = wlow(d.m1)
def matrix(h, lim, third=.05, slow=1., tmax=9., n=120000):
    z = h.sample(n, replace=True, random_state=1); lo, hi = h.m1.min(), h.m1.max(); i = g.choice(np.flatnonzero((mq > lo) & (mq < hi) & np.isfinite(rq)), n); T = []
    for k in ("cut", "normal"):
        ms = wdmass(n, g, k); M = z.m1.values * np.exp(.03 * g.normal(size=n)); age = g.random(n) * tmax * 1e9 / (slow if k == "cut" else 1.); W = COOL3(np.c_[np.clip(ms, .3, 1.2), np.log10(np.clip(age, 3e6, None))]); a5 = 5 * np.log10(z.parallax.values) - 10; f = 10**(-.4 * (W - np.c_[z.phot_g_mean_mag, z.phot_bp_mean_mag, z.phot_rp_mean_mag] - a5[:, None])); l = f[:, 0]; w = g.random(n) < third; b = M * g.uniform(.3, 1, n); Mt = np.where(w, M * .93 + b * .8, M)
        a = np.abs(ms / (ms + Mt) - l / (1 + l)) * (ms + Mt)**(1 / 3) * z.Py.values**(2 / 3) * z.parallax.values + z.sa.values * g.normal(size=n); m2 = comp((a / z.parallax.values)**3 / z.Py.values**2, z.m1.values); ok = rq[i] - 2.5 * np.log10((1 + f[:, 1]) / (1 + f[:, 2])) > lim; T.append([((m2 > wlow(z.m1.values)) & (m2 < .47) & ok).mean(), ((m2 > .52) & (m2 < .75) & ok).mean()])
    return np.array(T).T
def share(nc, nn, L, n=100000):
    a, b = g.gamma(nc + .5, 1, n), g.gamma(nn + .5, 1, n); x = np.linalg.solve(L, np.stack([a, b])); c = np.clip(x[0], 0, None); f = c / (c + x[1]); y = np.linalg.solve(L, [nc, nn]); return max(y[0], 0) / (max(y[0], 0) + y[1]), *np.percentile(f, [2.5, 50, 97.5, 95])
out = []
def table(nm, h, lim=-.10, **kw):
    h = h[h.blue > lim]
    for P in BINS + ((.3, 5.5),):
        x = h[h.Py.between(*P)]; nc, nn = ((x.m2 > x.wl) & (x.m2 < .47)).sum(), x.m2.between(*NOR).sum(); gap = x.m2.between(.47, .52).sum()
        if nn < 5: continue
        L = matrix(x, lim, **kw); s = share(nc, nn, L); out.append((nm, *P, nc, gap, nn, *s)); print(f"{nm:26s} P {P[0]} to {P[1]}: cut {nc}, gap {gap}, normal {nn} | expected leak {nn * L[1, 0] * 0 + nn * L[0, 1] / L[1, 1]:.1f} | share {s[0]:.3f}, 95% {s[1]:.3f} to {s[3]:.3f}, upper limit {s[4]:.3f}", flush=True)
if __name__ == "__main__":
    A0 = d[d.m1 < .48]; print("hosts", len(A0)); table("PRIMARY", A0); table("no blue cut", A0, lim=-9.); table("third stars 15%", A0, third=.15); table("no third stars", A0, third=0.); table("stripped cool 2x slower", A0, slow=2.); table("ages to 5 Gyr", A0, tmax=5.); table("S38 > 40", A0[A0.S > 40]); table("e < 0.1", A0[A0.eccentricity < .1]); table("e > 0.1", A0[A0.eccentricity > .1]); table("hosts 0.48 to 0.56", d[d.m1.between(.48, .56)])
    pd.DataFrame(out, columns="sample P0 P1 cut gap normal share lo med hi ul95".split()).to_csv(D + "open.csv", index=False); d.to_parquet(D + "open.parquet"); c = A0[(A0.blue > -.1) & (A0.m2 > A0.wl) & (A0.m2 < .47)]; n = A0[(A0.blue > -.1) & A0.m2.between(*NOR)]; print("eccentricity < 0.1: cut", (c.eccentricity < .1).mean().round(2), "normal", (n.eccentricity < .1).mean().round(2))
