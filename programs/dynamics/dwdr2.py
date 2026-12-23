"""Goal F, repaired rule R2 (after the main look, before the held-out sample): injections with two real images (inj2), chi2 limit only for a < 1 AU, bins to 7 AU. dwdr2.py tag [tag ...]"""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/dynamics"); from dwdfc import sma, D; from scipy.stats import gamma
np.set_printoptions(linewidth=170, precision=2, suppress=True)
B = np.array([.1, .2, .35, .6, .8, 1.25, 2., 2.8, 4., 7.]); T = np.r_[.05, B, 10., 16.]; T[-3] = 7.; L = np.log10(T[1:] / T[:-1]); nb = len(B) - 1
pull = lambda r: r.a0 / r.plx / r.P**(2 / 3)
def accept(r): a = sma(r.P); return ((r.z > 14) & (r.e < .8) | (r.z > 22) & (r.e < .92)) & (r.x2 < np.where(a > 1, 1e4, np.where(r.g > 14, 5, 10))) & (pull(r) > .1) & (pull(r) < .75) & (r.plx > 0)
def eff(t, ke=0):
    i = pd.read_parquet(D + f"inj2_{t}.parquet"); i = i[(i.ei < .9) if ke == 0 else (i.ei < .3)]; ok = accept(i); j = np.digitize(i.ai, T) - 1; k = np.digitize(sma(i.P), B) - 1; return np.array([[((j == a) & ok & (k == b)).sum() for b in range(nb)] for a in range(len(L))]) / np.bincount(j, minlength=len(L))[:, None]
def stars(t):
    q = pd.read_parquet(D + f"SEALED_data_{t}.parquet"); q = q[q.z.notna()].copy(); ir = pd.read_parquet(D + ("ir" + (t[-4:] if t[-4:] in ("_far", "_mid") else "") + ".parquet")).set_index("source_id"); q["red"] = q.source_id.map(ir.red).fillna(False).astype(bool); q["a"] = sma(q.P); q["A"] = pull(q); q["acc"] = accept(q); return q
def dens(n, M, ke=0, draws=20000):
    """density per factor 10 in broad ranges (EM unfolding for the shape, Poisson errors)"""
    f = np.full(len(L), .01)
    for _ in range(300): mu = (f * L) @ M; f = f * ((M * (n / np.maximum(mu, 1e-9))) @ np.ones(nb)) / np.maximum(M.sum(1), 1e-9); f[0] = f[1]; f[-2:] = f[-3]
    return f
RG = {"0.1 to 0.6": (0, 3), "0.6 to 0.8": (3, 4), "0.8 to 2.8": (4, 7), "2.8 to 7": (7, 9)}
def report(tags, lab=""):
    n = 0; M = 0; N = 0; Q = []
    for t in tags: q = stars(t); w = q[q.acc & ~q.red]; n = n + np.histogram(w.a, B)[0]; M = M + len(q) * eff(t); N += len(q); Q.append(q[q.acc])
    print(lab, "stars", N, "white dwarf pairs", n, "red", np.histogram(pd.concat(Q).query("red").a, B)[0]); e1 = (.01 * L) @ M; print("   expected for 1% per factor 10:", e1); o = {}
    for k, (a, b) in RG.items(): c, x = n[a:b].sum(), e1[a:b].sum(); o[k] = (c, x); print(f"   {k} AU: {c} pairs, {c / x:.2f}% per factor 10 ({gamma.ppf(.16, c + .5) / x:.2f} to {gamma.ppf(.84, c + .5) / x:.2f})")
    g = np.random.default_rng(1); d = {k: g.gamma(c + .5, size=200000) / x for k, (c, x) in o.items()}; print("   chance that 0.8-2.8 is not lower than 0.1-0.6: %.6f; than 2.8-7: %.4f" % ((d["0.8 to 2.8"] >= d["0.1 to 0.6"]).mean(), (d["0.8 to 2.8"] >= d["2.8 to 7"]).mean())); return n, M, d, pd.concat(Q)
if __name__ == "__main__": report(sys.argv[1:])[3].to_parquet(D + "r2_" + "_".join(sys.argv[1:]) + ".parquet")
