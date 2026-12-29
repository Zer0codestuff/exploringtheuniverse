"""PREDICTION (frozen before the comparison): how many quasar pairs of 60 to 200 mas, fainter point > 20% of the light, should our census of 102,193 quasars (z 1.5 to 3.5) hold,
if the counts of Shen et al. 2023 (2208.04979, Table 3, 0.3 to 3.1 arcsec, z > 1.5, G < 20.25) are carried inwards? Laws: flat per log separation, fitted slope, constant per linear separation (dynamical friction, time ~ r).
usage: dualpred.py"""
import sys; sys.path.insert(0, "nodes/dark-matter-not-billion-sun-black-holes"); import numpy as np, pandas as pd, limit as L; from scipy.stats import poisson, nbinom
N_PAR = 134796; c = np.arange(.4, 3.01, .2); RAW = np.array([1, 9, 7, 4, 6, 6, 1, 5, 3, 6, 4, 2, 3, 3]); COR = np.array([8., 21, 9.2, 4.7, 6.9, 6.5, 1, 5, 3, 6.1, 4, 2, 3, 3]); lo, hi = c - .1, c + .1
DG = np.array([11, 10, 9, 6, 4, 3, 4, 2, 4, 5, 0, 2, 0, 0, 0, 0]); dgc = .1 + .2 * np.arange(16)      # their Figure 8, 60 pairs, read from the vector graphics
LENS = 10 ** (-4 + (np.array([235.0, 227.9, 217.3, 214.4, 199.2, 187.5, 164.5, 147.1, 144.7, 136.6, 116.2, 104.9, 72.1, 57.0, 51.0]) - 230.0) / 132.2)      # their Figure 6, lens mock per 0.2 arcsec bin centred at 0.1, 0.3, ...
def integ(a, b, g): return np.log10(b / a) if abs(g) < 1e-9 else (b ** g - a ** g) / (g * np.log(10))      # integral of s^g dlog10 s
def post(g, use):      # log likelihood of slope g with the amplitude (per dex at 1 arcsec) on a grid
    A = np.geomspace(5e-5, 5e-3, 500); m = N_PAR * A[:, None] * integ(lo[use], hi[use], g) / (COR / RAW)[use]; return A, poisson.logpmf(RAW[use], m).sum(1)
def main():
    S = pd.read_csv("nodes/dark-matter-not-billion-sun-black-holes/data/spectroscopic_quasars.csv.gz"); q = S[S.z.between(1.5, 3.5) & (S.G < 20.25)]; print("our quasars", len(q), "median G", round(q.G.median(), 2), "median z", round(q.z.median(), 2), "faint end", np.percentile(q.G, [90, 99, 100]).round(2))
    E = L.Efficiency(pd.read_csv("nodes/dark-matter-not-billion-sun-black-holes/data/injected_pairs.csv")); G = q.G.values
    cum = lambda m: np.searchsorted(np.sort(G), m) / len(G)      # share of quasars brighter than m
    f = 10 ** (-.4 * dgc); f = f / (1 + f)
    # intrinsic chance of a companion fainter by dG: observed / (share of primaries for which it is still brighter than 20.25)
    Gs = np.sort(np.random.default_rng(0).choice(G, 20000)); comp = np.array([np.mean(L.counts(np.arange(16, 20.25 - d, .01)) * .01) * len(np.arange(16, 20.25 - d, .01)) for d in dgc]); full = L.counts(np.arange(16, 20.25, .01)).sum() * .01; pI = DG / 60 * full / comp
    Gt = np.percentile(G, np.arange(2.5, 100, 5)); out = {}
    for name, p, boost in (("careful: observed ratios, no brightness correction", DG / 60, False), ("full: corrected for the flux limit and for the combined light", pI, True)):
        ss = np.geomspace(.06, .2, 29); mid = np.sqrt(ss[1:] * ss[:-1]); K = np.zeros(len(mid))
        for k, fk, pk in zip(dgc, f, p):
            if fk > .2:
                b = L.counts(Gt + 2.5 * np.log10(1 + 10 ** (-.4 * k))) / L.counts(Gt) if boost else np.ones(len(Gt))
                for g_, b_ in zip(Gt, b): K += pk * b_ / len(Gt) * E(mid * 1000, np.full(len(mid), fk), np.full(len(mid), g_))
        out[name] = (mid, K); print(f"\n{name}: share of pairs inside the ratio cut {p[f > .2].sum():.2f}, mean efficiency x ratio factor, per log separation {K.mean():.3f}")
        for law, gs, use in (("flat per log, norm 0.3 to 1.5 arcsec", [0.], hi < 1.55), ("flat per log, norm 0.3 to 3.1", [0.], hi < 9), ("fitted slope, 0.3 to 3.1", np.linspace(-1.5, 1.5, 61), hi < 9), ("constant per linear separation, norm 0.3 to 1.5", [1.], hi < 1.55), ("constant per linear separation, norm 0.3 to 3.1", [1.], hi < 9)):
            X, W, Gm = [], [], []
            for g in gs:
                A, l = post(g, use); X += list(A * len(q) * (np.log10(ss[1:] / ss[:-1]) * mid ** g * K).sum()); W += list(l); Gm += [g] * len(A)
            X, W, Gm = map(np.array, (X, W, Gm)); W = np.exp(W - W.max()); W /= W.sum(); o = np.argsort(X); cw = np.cumsum(W[o]); a = np.interp([.16, .5, .84], cw, X[o]); t = np.linspace(-3, 3, 41); tw = np.exp(-t * t / 2); tw /= tw.sum(); P = {n: sum(w * (W * poisson.cdf(n, X * np.exp(.2 * v))).sum() for v, w in zip(t, tw)) for n in (1, 3, 4)}
            extra = f"; slope {np.sum(W * Gm):.2f} +- {np.sqrt(np.sum(W * Gm ** 2) - np.sum(W * Gm) ** 2):.2f}, best chi {W.max():.3f}" if len(gs) > 1 else ""
            print(f"  {law:50s} expected doubles {a[1]:5.1f} (68%: {a[0]:.1f} to {a[2]:.1f}); chance of <= 4: {P[4]:.2g}, <= 3: {P[3]:.2g}{extra}")
    print("\nlens mock of their Figure 6 per 10,000 quasars and bin of 0.2 arcsec:", (LENS * 1e4).round(2), "sum 0.3 to 3.1:", (np.r_[(LENS[1:-1] + LENS[2:]) / 2] ).sum().round(6) if 0 else round(np.interp(c, .1 + .2 * np.arange(15), LENS).sum() * 1e4, 2), "against observed", round(COR.sum() / N_PAR * 1e4, 2)); lm = np.interp(c, .1 + .2 * np.arange(15), LENS) * N_PAR; print("observed corrected minus lens mock per bin:", (COR - lm).round(1), "sum below 1.5 arcsec", (COR - lm)[hi < 1.55].sum().round(1), "all", (COR - lm).sum().round(1))
if __name__ == "__main__": main()
