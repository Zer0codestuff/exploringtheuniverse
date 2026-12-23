"""Goal F: decision rule and its power, from injections and counts of usable stars only. dwdrule.py power tag [tag] | open tag [tag]
Density of double white dwarfs per factor 10 of a: f = C a^s, times (1 - D) inside a notch [a1, a2]. Lambda = 2 ln L(best notch) - 2 ln L(power law), calibrated by simulation."""
import sys, numpy as np, pandas as pd; from dwdfc import load, wdq, sma, D as DD
T = np.array([.05, .1, .2, .35, .6, .8, 1.25, 2., 2.8, 4., 6.3, 10.]); B = T[1:10]; L = np.log10(T[1:] / T[:-1]); mid = np.sqrt(T[1:] * T[:-1]); nb = len(B) - 1
S = np.linspace(-1.5, 1.5, 61); DG = np.r_[np.linspace(0, .95, 20), 1.]; NO = [(a, b) for a in (.2, .35, .6, .8) for b in (2., 2.8)]; FIX = (.8, 2.); NO = [FIX] + [x for x in NO if x != FIX]
pull = lambda r: r.a0 / r.plx / r.P**(2 / 3)
def accept(r, amin=.1): return ((r.z > 14) & (r.e < .8) | (r.z > 22) & (r.e < .92)) & (r.x2 < np.where(r.g > 14, 5, 10)) & (pull(r) > amin) & (pull(r) < .75) & (r.plx > 0)
def effic(i, kq, ke, amin):
    w = wdq(i.dq, kq) * {0: i.ei < .9, 1: i.ei < .5}[ke]; ok = accept(i, amin); jt = np.digitize(i.ai, T) - 1; jm = np.digitize(sma(i.P), B) - 1; return np.array([[w[(jt == j) & ok & (jm == k)].sum() for k in range(nb)] for j in range(len(L))]) / np.array([w[jt == j].sum() for j in range(len(L))])[:, None]
def setup(tags, kq=1, ke=0, amin=.1):
    """stars * efficiency, summed over the magnitude groups: expected counts = f * L @ M"""
    M = 0
    for t in tags: q = pd.read_parquet(DD + f"SEALED_data_{t}.parquet"); M = M + q.z.notna().sum() * effic(load("inj", [t]), kq, ke, amin)
    return M
def templates(M):
    f = np.array([[(mid**s) * np.where((T[:-1] >= a - 1e-9) & (T[1:] <= b + 1e-9), 1 - d, 1) for s in S for d in DG] for a, b in NO]); return np.maximum((f * L) @ M, 1e-9)        # notch, s*D, bin
def fits(n, mu):
    """ln L with the constant profiled: n (sims, bins) -> (sims, notch, S, D)"""
    N = n.sum(1); l = n @ np.log(mu / mu.sum(2, keepdims=True)).reshape(-1, mu.shape[2]).T; return (l + (N * np.log(np.maximum(N, 1)) - N)[:, None]).reshape(len(n), len(NO), len(S), len(DG))
def lam(n, mu): l = fits(n, mu); l0 = l[:, 0, :, 0].max(1); return 2 * (l.max((1, 2, 3)) - l0), 2 * (l[:, 0].max((1, 2)) - l0), l
def null(M, mu, C, s, m=20000, g=np.random.default_rng(3)): r = [lam(g.poisson((C * mid**s * L) @ M, (2000, nb)), mu)[:2] for _ in range(m // 2000)]; return np.concatenate([x[0] for x in r]), np.concatenate([x[1] for x in r])
def upper(l):
    """95% upper limit of the depth D in the fixed notch (profile likelihood)"""
    p = l[:, 0].max(1); k = p.argmax(1); d = 2 * (p.max(1)[:, None] - p); return np.array([DG[max(np.where(x < 2.71)[0].max(), i)] for x, i in zip(d, k)])
if __name__ == "__main__":
    np.set_printoptions(linewidth=170, precision=2, suppress=True); tags = sys.argv[2:]
    if sys.argv[1] == "power":
        g = np.random.default_rng(9); M = setup(tags); mu = templates(M); print("bins", B); print("counts for 2.8% per factor 10, flat:", (.028 * L) @ M, "sum %.0f" % ((.028 * L) @ M).sum())
        for C in (.028, .014):
            for s in (0., -.3): a, b = null(M, mu, C, s); q = np.quantile(a, [.95, 1 - .00135]), np.quantile(b, [.95, 1 - .00135]); print(f"C {C} s {s}: thresholds (2 sigma, 3 sigma one-sided) scan", q[0], "fixed", q[1]); 
            for no in ((.8, 2.), (.35, 2.8), (.2, 2.8)):
                for d in (0., .5, .7, .9):
                    f = C * np.where((T[:-1] >= no[0] - 1e-9) & (T[1:] <= no[1] + 1e-9), 1 - d, 1) * L; n = g.poisson(f @ M, (3000, nb)); x, y, l = lam(n, mu); print(f"   C {C} notch {no} depth {d}: counts {n.sum(1).mean():.0f}, scan > 3 sigma {(x > q[0][1]).mean():.2f}, fixed > 3 sigma {(y > q[1][1]).mean():.2f}, limit on depth < 0.5: {(upper(l) < .5).mean():.2f}")
