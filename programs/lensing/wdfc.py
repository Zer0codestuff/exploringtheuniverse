"""Goal M forecast: pairs of white dwarfs that the raw images (60 to 200 mas, share of the fainter > 0.2) should show, for a density that jumps from the valley to the plateau at X au."""
import numpy as np, pandas as pd; from scipy.stats import poisson; rng = np.random.default_rng(3); S = pd.read_parquet("data/lensing/wd/stars.parquet"); d = 1000 / S.parallax.values
P = pd.read_csv("data/lensing/wd/wide.csv"); w = P[(P.dG < 1.5) & P.sep.between(60, 240)]; n = len(w); L = np.log10(240 / 60); print("plateau, dG < 1.5:", n, "pairs, %.2f +- %.2f%% per factor 10" % (100 * n / len(S) / L, 100 * n ** .5 / len(S) / L)); al = P[P.sep.between(60, 240)]; f = n / len(al); print("share of wide pairs with dG < 1.5: %.2f" % f)
B = np.array([4, 5, 6.5, 8, 10, 12.5, 16, 20]); T = np.array([60, 80, 100, 130, 160, 200.]); E = [.47, .83, .89, .83, .79]; g = np.geomspace(1, 30, 1201); m = np.sqrt(g[1:] * g[:-1]); dl = np.log10(g[1] / g[0]); W = np.zeros(len(m))
for t0, t1, e in zip(T[:-1], T[1:], E): W += e * dl * ((m[None] / d[:, None] * 1000 >= t0) & (m[None] / d[:, None] * 1000 < t1)).sum(0) if False else e * dl * (np.searchsorted(np.sort(d), 1000 * m / t0, "right") - np.searchsorted(np.sort(d), 1000 * m / t1, "right"))
# W = stars x decades x efficiency at each separation
H = 1.03e-2; V = .52e-2 * f
def exp(X, h=H): return (W * np.where(m < X, V, h))
for a, b in zip(B[:-1], B[1:]): print(f"{a:.1f} to {b:.1f} au: star decades x efficiency {W[(m >= a) & (m < b)].sum():.0f}, plateau {H * W[(m >= a) & (m < b)].sum():.1f}, valley {V * W[(m >= a) & (m < b)].sum():.1f}")
Xs = np.array([3, 5, 7, 10, 14, 20, 30.]); sg = .12e-2
print("all: " + ", ".join(f"X={x:.0f}: {exp(x).sum():.0f}" for x in Xs)); print("empty below X: " + ", ".join(f"X={x:.0f}: {(W * np.where(m < x, 0, H)).sum():.0f}" for x in Xs))
gx = np.geomspace(2.5, 40, 60); M = np.array([exp(x) for x in gx]); cum = lambda q: q
for X in (3, 5, 7, 10, 14, 20):
    R = []; null = []
    for _ in range(400):
        h = rng.normal(H, sg); q = rng.poisson(exp(X, h)); hs = np.linspace(.7e-2, 1.4e-2, 15); ll = np.array([[(q[q > 0] * np.log((W * np.where(m < x, V, a))[q > 0] + 1e-12)).sum() - (W * np.where(m < x, V, a)).sum() - .5 * ((a - H) / sg) ** 2 for a in hs] for x in gx[::2]]).max(1); R.append(gx[::2][ll.argmax()]); null.append(2 * (ll.max() - ll[0]))
    print(f"true X {X}: fitted {np.percentile(R, 16):.1f} to {np.percentile(R, 84):.1f}; no edge above 2.5 au rejected at 2 sigma in {np.mean(np.array(null) > 4):.0%}, 3 sigma {np.mean(np.array(null) > 9):.0%}")
