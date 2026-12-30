"""Share h of physical pairs among confirmed two-image quasar pairs from published spectra of both points, and the pile-up B with its error carried through.
Sample: Gaia multi-peak selection, z 1.5 to 3.5, separation 0.3 to 1.5 arcsec, both points are quasars, no quads.
M = 2512.11960 table 1, S = 2305.11850 table 2, O = 2305.07396 table 4, C = 2301.03091 table 2, E = 2610.27086 (ERIS).
Model histograms (projected distance, bins of 30/19 kpc) read off the published figures: ASTRID 2208.04970 fig. 3, Romulus25 2403.17076 fig. 7."""
import numpy as np, pandas as pd
from scipy.stats import beta, poisson
rng = np.random.default_rng(2); M = 400000
S = [l.split() for l in """J0032-1053 2.439 0.662 dual M
J0637-4137 2.743 0.414 dual M
J2204-6530 1.880 0.416 dual M
J2228-3047 1.949 0.377 dual S
J0109-3529 1.570 0.690 dual E
J1613+1708 1.550 0.710 dual C
J0034-1623 1.994 0.590 lens M
J0317-5604 1.932 0.500 lens M
J0404-2836 1.890 0.548 lens M
J0802+1944 1.778 0.340 lens M
J2257-6555 1.633 0.407 lens M
J0525-4153 2.161 0.300 lens S
J1059+0622 2.209 0.579 lens S
J0950+4329 1.767 0.370 lens O
J1335+0527 1.959 0.810 lens E
J2019-2525 2.009 0.780 lens E
J2117+1057 1.610 0.430 lens E""".splitlines()]
s = pd.DataFrame(S, columns="name z sep cls ref".split()); s.to_csv("data/lensing/dual/confirmed.csv", index=False)
d, l = (s.cls == "dual").sum(), (s.cls == "lens").sum()
L = pd.read_csv("data/lensing/dual/lemon23.tsv", sep="\t", comment="#", dtype=str).iloc[2:]
for c in ("Sep", "z"): L[c] = pd.to_numeric(L[c].str.strip(), errors="coerce")
q = L[L.z.between(1.5, 3.5) & (L.Sep <= 1.5)]; print("Lemon 2023, z 1.5 to 3.5, up to 1.5 arcsec:", q.Class.str.strip().value_counts().to_dict())
T = pd.read_csv("data/lensing/dual/curve.csv"); t, w = T.iloc[0], T[(T.lo >= 300) & (T.hi <= 1500)]; X = lambda r: r.comp * np.log10(r.hi / r.lo) * t.N / 1e4
ew, et = sum(X(r) for r in w.itertuples()), X(t); err = lambda x: np.exp(rng.normal(0, x, M))
R = np.maximum(rng.gamma(w.n.sum() + .5, 1, M) - w.stars.sum(), 1e-3) / (ew * err(.06)); E = et * err(.12)
for nm, a, b in (("published pairs", d, l), ("early half (z < 1.94)", (s.z.astype(float)[s.cls == "dual"] < 1.94).sum(), (s.z.astype(float)[s.cls == "lens"] < 1.94).sum()),
                 ("late half", (s.z.astype(float)[s.cls == "dual"] >= 1.94).sum(), (s.z.astype(float)[s.cls == "lens"] >= 1.94).sum())):
    h = rng.beta(a + .5, b + .5, M); print(f"{nm}: {a} physical, {b} lenses, h = {np.median(h):.2f} ({np.percentile(h, 2.5):.2f} to {np.percentile(h, 97.5):.2f})")
    print(f"   flat law expects {np.median(R*E*h):.1f} physical pairs; P(<=3) {poisson.cdf(3, R*E*h).mean():.3f}, P(<=4) {poisson.cdf(4, R*E*h).mean():.3f}")
    for n in (3, 4):
        B = rng.gamma(n + .5, 1, M) / E / (R * h); print(f"   count {n}: B = {np.median(B):.2f}, 68% {np.percentile(B, 16):.2f} to {np.percentile(B, 84):.2f}, below {np.percentile(B, 95):.2f} (95%), {np.percentile(B, 99):.2f} (99%)")
# models
def model(c, lo=(.5, 1.7), hi=(2.5, 12.6), inner="linear"):
    e = np.arange(len(c) + 1) * 30 / 19; n = lambda a, b: sum(x * max(0, min(b, e[i + 1]) - max(a, e[i])) / (e[i + 1] - e[i]) for i, x in enumerate(c))
    return (n(*lo) / np.log10(lo[1] / lo[0])) / (n(*hi) / np.log10(hi[1] / hi[0]))
for nm, c in (("ASTRID z 2", [433, 207, 83, 70, 52, 33, 40, 25]), ("ASTRID z 3", [148, 40, 21, 26, 17, 14, 13, 12]), ("Romulus25 all z", [18, 19, 4, 3, 4, 0, 2, 2])):
    print(f"{nm}: B = {model(c):.2f}; if all pairs of the first bin lie above 0.5 kpc {model([c[0]/.684]+c[1:]):.2f}")
