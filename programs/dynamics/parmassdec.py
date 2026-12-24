"""Goal G: true distribution of the mass of the younger white dwarf (errors removed) from the mass chains, in three ranges of separation; and the same for the 300 made-up pairs as a check."""
import numpy as np, pandas as pd, glob, os, sys; D = "data/dynamics/dwd/"; m = pd.read_csv("nodes/white-dwarf-pairs-valley-at-1-au/masses.csv"); B = np.array([.2, .40, .475, .54, .60, .70, 1.35]); W = np.diff(B); g = np.random.default_rng(1)
def lik(i): c = pd.read_parquet(D + f"mass/{i}.parquet"); y = np.where(c.tb < c.tf, c.mb, c.mf); return np.histogram(y, B)[0] / len(c) / W
L = np.array([lik(i) for i in m.source_id])
def em(L, n=400):
    f = np.ones(L.shape[1]) / L.shape[1]
    for _ in range(n): r = L * f; r /= r.sum(1, keepdims=True); f = r.mean(0)
    return f
print("bins", B)
for a, b in ((.1, .35), (.35, .85), (.85, 2.85), (.1, 2.85)):
    k = np.where(m.a.between(a, b))[0]; f = em(L[k] + 1e-6); bt = np.array([em(L[g.choice(k, len(k))] + 1e-6) for _ in range(300)]); lo, hi = np.percentile(bt, [16, 84], 0); h = bt[:, :2].sum(1); print(f"{a} to {b} AU, {len(k)} pairs:", f.round(2), "from", lo.round(2), "to", hi.round(2), "| below 0.475: %.2f (%.2f to %.2f)" % (f[:2].sum(), *np.percentile(h, [2.5, 97.5])), "| above 0.54: %.2f (%.2f to %.2f)" % (f[3:].sum(), *np.percentile(bt[:, 3:].sum(1), [2.5, 97.5])))
