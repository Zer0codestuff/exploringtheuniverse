"""Goal K: opens the companion masses of the red dwarf hosts. Written before the freeze, run after it. cut_mdopen.py [S38 limit]"""
import cut_md as C, sys, numpy as np, pandas as pd, joblib; from cut_md import *
g = np.random.default_rng(4); LIM = float(sys.argv[1]) if len(sys.argv) > 1 else S0; Z = joblib.load(D + "zero_md.joblib"); d = C.hosts(); d = d[d.base].copy(); d["S"] = s38(d); d = C.add_m2(d[d.S > LIM]).reset_index(drop=True)
T = F.family(d, Z, d.A.values, d.eA.values, d.parallax.values, d.m1.values); d[["Ld", "Ls", "Lp", "Lw", "rs", "rp", "rw"]] = T; d["win"] = np.where(d.m2.between(*CUT), "cut", np.where(d.m2.between(*NOR), "normal", "other")); d["pd"] = np.nan
inj = joblib.load(D + "md_inj.joblib"); cal = {}
for k in ("cut", "normal"):      # what the mixture fit gives for made-up samples of known share, 300 stars each: found = c0 + c1 * true
    x, y = [], []
    for f in np.linspace(0, 1, 11):
        for r in range(6): n = 300; a, b = inj[k]; i, j = g.integers(0, len(a), int(n * f)), g.integers(0, len(b), n - int(n * f)); y.append(F.share(np.r_[a[i], b[j]], n=0)[0][0]); x.append(f)
    cal[k] = np.polyfit(x, y, 1)[::-1]; print("light test,", k, "window: found =", cal[k].round(3), "* (1, true)")
zz = d.sample(200000, replace=True, random_state=2); LK = {}
for p in BINS + ((.3, 5.5),):
    z = zz[zz.Py.between(*p)]; M = []
    for k in ("cut", "normal"): m2, s = observe(z, wdmass(len(z), g, k), g); ok = s > LIM; M.append([((m2 > lo) & (m2 < hi) & ok).sum() / ok.sum() for lo, hi in (CUT, NOR)])
    LK[p] = np.array(M).T      # [window, kind]
def cell(q, p, boot=0):
    r = []
    for b in range(boot + 1):
        N = []
        for k in ("cut", "normal"):
            x = q[k]; n = len(x); s = 0.
            if n: x = x[g.integers(0, n, g.poisson(n))] if b else x; s = F.share(x, n=0)[0][0] if len(x) else 0.; s = np.clip((s - cal[k][0]) / cal[k][1], 0, 1) if n > 15 else s; n = len(x)
            N.append(n * s)
        t = np.linalg.solve(LK[p], N); r.append((N[0], N[1], t[0], t[1], max(t[0], 0) / max(max(t[0], 0) + t[1], 1e-9)))
    return np.array(r)
out = []
def table(sel, nm, boot=200):
    for p in BINS + ((.3, 5.5),):
        x = d[sel & d.Py.between(*p)]; q = {k: x.loc[x.win == k, ["Ld", "Ls", "Lp", "Lw", "rs", "rp", "rw"]].values for k in ("cut", "normal")}
        if len(q["normal"]) < 5: continue
        r = cell(q, p, boot); lo, hi = np.percentile(r[1:, 4], [2.5, 97.5]); out.append((nm, p[0], p[1], len(q["cut"]), len(q["normal"]), *r[0], lo, hi)); print(f"{nm} P {p}: stars in window {len(q['cut'])} / {len(q['normal'])}, dark {r[0,0]:.0f} / {r[0,1]:.0f}, after leakage {r[0,2]:.0f} / {r[0,3]:.0f}, share {r[0,4]:.3f} ({lo:.3f} to {hi:.3f})", flush=True)
al = d.S > 0; table(al, "all"); table(d.S > 2 * LIM, "S38 > 2x"); table(d.eccentricity < .1, "e < 0.1"); table(d.eccentricity > .1, "e > 0.1"); table(d.m1 < .47, "host < 0.47"); table(d.m1 >= .47, "host > 0.47")
for w in ("cut", "normal"):
    k = d.win == w; _, _, p = F.share(T[k.values], n=0); d.loc[k, "pd"] = p; q = d[k]; print(w, "p(dark) > 0.8:", (p > .8).sum(), "< 0.2:", (p < .2).sum(), "| share with e < 0.1: dark", (q.eccentricity[q.pd > .8] < .1).mean().round(2), "not dark", (q.eccentricity[q.pd < .2] < .1).mean().round(2))
pd.DataFrame(out, columns="sample P0 P1 n_cut n_normal dark_cut dark_normal cut normal share lo hi".split()).to_csv(D + f"md_share_{LIM:.0f}.csv", index=False); d.to_parquet(D + f"md_open_{LIM:.0f}.parquet")
