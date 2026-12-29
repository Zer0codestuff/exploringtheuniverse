"""Goal K: could DR4 leave out the light white dwarfs? The same planted orbits beside the same hosts (cut_inject.py), companion masses drawn over the whole windows 0.30 to 0.47 and 0.52 to 0.75."""
import numpy as np, pandas as pd
A = lambda m, M: m / (m + M)**(2 / 3); g = np.random.default_rng(4); r = pd.read_parquet("data/dynamics/cut/inject.parquet")
f = lambda m: A(m, r.m1) / A(.40, r.m1); S = lambda m: r.S40 * f(m); u2 = lambda m: 1 + (r.ruwe40**2 - 1) * f(m)**2 / 9      # ruwe per CCD, nine CCDs per visit
for m, c in ((.33, "33"), (.60, "60")): print(f"scaling checked on planted {m}: significance ratio median {(S(m) / r['S' + c]).median():.4f}, 1 to 99% {np.percentile(S(m) / r['S' + c], [1, 99]).round(3)}; ruwe {(np.sqrt(1 + (r.ruwe40**2 - 1) * f(m)**2) / r['ruwe' + c]).median():.4f}, {np.percentile(np.sqrt((1 + (r.ruwe40**2 - 1) * f(m)**2).clip(0)) / r['ruwe' + c], [1, 99]).round(3)}")
T = []; days = r.P * 365.25; s38 = S(.38); K = 400
RULES = {"significance > 12": lambda m: S(m) > 12, "DR3 rule, 158/sqrt(P)": lambda m: S(m) > np.maximum(12, 158 / np.sqrt(days)), "both, and ruwe > 1.4": lambda m: (S(m) > np.maximum(12, 158 / np.sqrt(days))) & (u2(m) > 1.96), "ruwe > 1.25": lambda m: u2(m) > 1.25**2}
draw = lambda lo, hi: g.uniform(lo, hi, len(r))
for nm, k in (("0.3 to 0.9", r.P < .9), ("0.9 to 1.1 (one year)", r.P.between(.9, 1.1)), ("1.1 to 2", r.P.between(1.1, 2)), ("2 to 5.5", r.P > 2), ("all", r.P > 0), ("all, S38 20 to 30", s38 < 30), ("all, smallest third of orbits", (A(.38, r.m1) * r.P**(2 / 3) * r.plx) < np.quantile((A(.38, r.m1) * r.P**(2 / 3) * r.plx)[s38 > 20], 1 / 3))):
    k = k & (s38 > 20)
    for rn, R in RULES.items():
        p = [np.mean([R(draw(*w))[k].mean() for _ in range(K // 10)]) for w in ((.30, .47), (.52, .75))]; T.append((nm, int(k.sum()), rn, *p, p[0] / p[1]))
t = pd.DataFrame(T, columns=["period_yr", "orbits", "rule", "light_0.30_0.47", "ordinary_0.52_0.75", "relative"]).round(4); print(t.to_string(index=False)); t.to_csv("nodes/stars-cut-short-missing-at-1-au/planted.csv", index=False)
print("smallest orbit in the sample for 0.38 [mas]:", (A(.38, r.m1) * r.P**(2 / 3) * r.plx)[s38 > 20].quantile([0, .01, .1]).round(3).tolist())
