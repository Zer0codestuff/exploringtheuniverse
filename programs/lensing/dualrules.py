"""Rules R1 to R3 of the frozen plan, applied to the internal curve (dualcurve.py): all doubles, physical pairs with 3 and 4, pile-up factor B.
B = physical pairs per log separation at 60 to 200 mas over the same at 0.3 to 1.5 arcsec. Wide physical pairs = wide doubles x dual share h (0.5 or 0.16); tight count 3 (J1528 is a lens) or 4."""
import numpy as np, pandas as pd
from scipy.stats import poisson, gamma
T = pd.read_csv("data/lensing/dual/curve.csv"); rng = np.random.default_rng(1); M = 400000
t, w = T.iloc[0], T[(T.lo >= 300) & (T.hi <= 1500)]; N = t.N; X = lambda r: r.comp * np.log10(r.hi / r.lo) * N / 1e4
ew, et = sum(X(r) for r in w.itertuples()), X(t); nw, sw = w.n.sum(), w.stars.sum()
print(f"wide 0.3 to 1.5 arcsec: {nw} doubles, {sw:.1f} stars; exposure {ew:.2f}; tight exposure {et:.2f} (10,000 quasars x dex)")
err = lambda s: np.exp(rng.normal(0, s, M)); R = np.maximum(rng.gamma(nw + .5, 1, M) - sw, 1e-3) / (ew * err(.06)); E = et * err(.12)
print("wide rate all doubles per 10,000 quasars per dex:", np.percentile(R, [2.5, 16, 50, 84, 97.5]).round(2))
mu = R * E; P = lambda m, n: poisson.cdf(n, m).mean()
print(f"R1 flat law, all doubles: expected {np.median(mu):.1f}, P(<=4) = {P(mu, 4):.2g} -> {'BROKEN' if P(mu, 4) < .003 else 'not broken by the rule (0.003)'}")
c = lambda lo, hi: (hi - lo) / 1000
for h in (1., .5, .16):
    m = mu * h; lin = m * 0
    print(f"R2 h = {h}: flat law expects {np.median(m):.1f} physical pairs; P(<=3) = {P(m, 3):.2g}, P(<=4) = {P(m, 4):.2g}")
    for n in (3, 4):
        q = rng.gamma(n + .5, 1, M) / E / (R * h); print(f"   R3 count {n}: B = {np.median(q):.2f} ({np.percentile(q, 16):.2f} to {np.percentile(q, 84):.2f}), below {np.percentile(q, 95):.2f} at 95%")
# the same with the dual share left open between 0.16 and 0.5 (flat in log)
h = np.exp(rng.uniform(np.log(.16), np.log(.5), M)); print(f"h open 0.16 to 0.5: P(<=3) = {P(mu*h, 3):.2g}; B(3) below {np.percentile(rng.gamma(3.5, 1, M) / E / (R * h), 95):.2f}")
print("tight rate, count 3 and 4 per 10,000 quasars per dex:", [np.percentile(rng.gamma(n + .5, 1, M) / E, [16, 50, 84]).round(2).tolist() for n in (3, 4)])
