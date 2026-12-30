"""Goal L: response K per bin of projected separation (immediate part, many rounds of fast.py) and slow part (slow3.py). Prints K = mean cosine per unit D, per |g_sky|^2, and the scaled form K = kap * s^2 g / (G M)."""
import glob, sys, numpy as np; sys.path.insert(0, "programs/dynamics"); import fall_sim as F
AU = F.AU; g = np.random.default_rng(2)
def immediate(al):
    fs = [f for f in sorted(glob.glob(f"data/dynamics/fall/fast_{al}_*.npz")) if "tmp" not in f]; Z = [np.load(f) for f in fs]; a = np.concatenate([z["a"] for z in Z]); tb, cb = (np.concatenate([z[k] for z in Z], 1) for k in ("tb", "cb")); w = a ** -.6; R = []
    for i in range(4):
        n = 200; b = np.add.reduceat if False else None; k = np.arange(len(a)) % n; A = np.bincount(k, w * cb[i], n); B = np.bincount(k, w * tb[i], n); f = A.sum() / B.sum() * 1.5; js = (A.sum() - A) / (B.sum() - B) * 1.5; R.append((f, np.sqrt((n - 1) * np.var(js))))
    return len(fs), R
if __name__ == "__main__":
    for al in (1.0, 1.2):
        n, R = immediate(al); print(f"e law {al}, {n} rounds:", "; ".join(f"{lo * AU:.0f}-{hi * AU:.0f} au K {k:.2f} +- {e:.2f}" for (lo, hi), (k, e) in zip(zip(F.BINS[:-1], F.BINS[1:]), R)))
    fs = glob.glob("data/dynamics/fall/slow_full_0.003_*.npz"); Z = [np.load(f) for f in fs]; a, c, s, ok, M = (np.concatenate([z[k] for z in Z]) for k in ("a", "c", "s", "ok", "M")); a = a * AU; print(len(fs), "slow files")
    for lo, hi in ((5e3, 1e4), (1e4, 2e4), (2e4, 5e4)): k = ok & (a > lo) & (a < hi); im = 2 * .5 * F.GG * ((a[k] / AU) ** 2 / (F.G * M[k])).mean(); print(f"  a {lo:.0f}-{hi:.0f}: slow {c[k].mean():+.2f} +- {c[k].std() / k.sum() ** .5:.2f}, across {s[k].mean():+.2f} +- {s[k].std() / k.sum() ** .5:.2f}; force ratio g a^2/GM {im:.1f}")
