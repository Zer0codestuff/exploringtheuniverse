"""Goal K: expected number of lenses if ALL dark matter were objects of one mass, and the 95% limit 3 / N, per region. N = sum over distance of area * rho * D^2 dD / M * chance (mean over 20 random pixels = mean over the area).
strict: threshold with 0.1 false peaks in the whole region (tail of the mirrored map, exponential). follow: threshold with 30 false peaks, all assumed to be removed by the epoch data. ideal: a path-following filter would find every lens nearer than the farthest distance where the chance is above half of its maximum."""
import sys, os, numpy as np, pandas as pd
OUT = "data/lensing/wander"; AREA = dict(bulge=398, disc=6765, lmc=79, smc=29, high=33983); PIX = 20 * 0.05245; TOT = {}
for r, A in AREA.items():
    if not (os.path.exists(f"{OUT}/res_null_{r}.pq") and os.path.exists(f"{OUT}/res_inject_{r}.pq")): continue
    n = pd.read_parquet(f"{OUT}/res_null_{r}.pq"); t = np.sort(n[n.kind == "both"]["T"].values)[::-1]; k = min(100, len(t) // 3); 
    if k < 5: sl, t0, k = 3.5, 30., max(len(t), 1)
    else: t0 = t[k]; sl = (t[:k] - t0).mean()
    thr = lambda nf: t0 + sl * np.log(k / PIX * A / nf); a, b = thr(.1), thr(30.); I = pd.read_parquet(f"{OUT}/res_inject_{r}.pq"); print(f"\n{r}: {A} square degrees, false-alarm tail exp(-T/{sl:.2f}), thresholds strict {a:.0f}, follow-up {b:.0f}; stars within the filter {I.n.median():.0f}")
    D = np.sort(I.D.unique()); e = np.sqrt(D[1:] * D[:-1]); e = np.r_[0, e, D[-1] * np.sqrt(D[1] / D[0])]; V = dict(zip(D, (e[1:] ** 3 - e[:-1] ** 3) / 3 * 1e9 * A * (np.pi / 180) ** 2)); rows = []
    nf = len(set(I.field)); per = I.groupby(["lm", "D"]).field.transform("size")
    for lm, g in I.groupby("lm"):
        w = g.rho * g.D.map(V) / 10 ** lm / g.groupby("D").field.transform("size"); Ns, Nf = (w * (g.T12 > a)).sum(), (w * (g.T12 > b)).sum(); p = (g.T12 > b).groupby(g.D).mean(); far = p.index[p > .5 * p.max()].max() if p.max() > .03 else 0; Ni = (w * (g.D <= far)).sum()
        rows.append((lm, Ns, Nf, Ni, far)); TOT.setdefault(lm, []).append((Ns, Nf, Ni))
    print(pd.DataFrame(rows, columns=["log M", "N strict", "N follow-up", "N ideal", "reach kpc"]).round(3).to_string(index=False))
print("\nALL REGIONS"); print("log M  N strict  N follow  N ideal   f95 strict  follow  ideal")
for lm, v in TOT.items(): s = np.sum(v, 0); print("%.1f %9.2f %9.2f %9.2f   " % (lm, *s), "  ".join("%.3g" % (3 / x) if x > 0 else "-" for x in s))
