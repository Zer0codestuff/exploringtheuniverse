"""Goal G: from parents to children with the frozen rules (LOG.md). Reads par/share_A.parquet and the host count, evolves each parent through the second mass transfer under each recipe, compares counts per separation bin and the mass of the younger white dwarf.
python parmodel.py [A|B] [mlo mhi]"""
import sys; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parratio; from dwdrecipe import rgb, agb, rl, RS; from scipy.stats import poisson; from scipy.special import logsumexp
D = "data/dynamics/par/"; E = np.array([.1, .2, .35, .6, .85, 1.7, 2.8, 4., 7.]); g = np.random.default_rng(3)
MCG = np.r_[np.linspace(.15, .47, 65), np.linspace(.525, 1.0, 96)]
ifmr = lambda m: np.where(m < 2.85, .489 + .08 * m, .184 + .187 * m)      # Cummings et al. 2018
def contact(a, Mg, Mo):
    """core mass at which the dying star first fills its lobe (nan: never)"""
    R = np.where(MCG < .48, rgb(np.minimum(MCG, .47)), agb(MCG, Mg[:, None])) * RS; R = np.where((MCG > .48) & (MCG > ifmr(Mg)[:, None]), 0, R); R = np.where((Mg[:, None] > 2.1) & (MCG < .33), 0, R); f = R >= (a * rl(Mg / Mo))[:, None]; k = f.argmax(1); return np.where(f.any(1), MCG[k], np.nan)
def evolve(a, Mg, Mo, rec, p):
    mc = contact(a, Mg, Mo); R = np.where(mc < .48, rgb(np.minimum(np.nan_to_num(mc, nan=.3), .47)), agb(np.nan_to_num(mc, nan=.6), Mg)) * RS; M = Mg + Mo; ai = np.minimum(a, R / rl(Mg / Mo))
    if rec == "alpha": af = mc * Mo / 2 / (Mg * (Mg - mc) / (p * R) + Mg * Mo / 2 / ai)
    elif rec == "gamma": f = 1 - p * (Mg - mc) / M; f = np.where(f > 0, f, np.nan); af = np.nan_to_num(ai * f**2 * (Mg * Mo)**2 / M * (mc + Mo) / (mc * Mo)**2, nan=1e-4)
    else: q0, q = Mg / Mo, mc / Mo; af = ai * (q0 / q)**2 * (1 + q0) / (1 + q) * np.exp(2 * (q - q0))
    mf = ifmr(Mg); no = np.isnan(mc); return np.where(no, a * M / (mf + Mo), af), np.where(no, mf, mc), no
def draw(par, w, n=200000, host=(.95, 1.25)):
    k = g.choice(len(par), n, p=w / w.sum()); m1, m2, ww, _, _ = parratio.run(out=True, N=2_000_000, seed=5); i = g.choice(len(m2), n, p=ww / ww.sum()); a = par.a.values[k] * np.exp(.08 * g.standard_normal(n)); return a, m2[i], np.clip(par.m2.values[k], .45, 1.1)
RECS = [("alpha", x) for x in (.25, .5, 1., 2., 4.)] + [("gamma", x) for x in (1.5, 1.75, 2.)] + [("stable", 0)]
if __name__ == "__main__":
    V = sys.argv[1] if len(sys.argv) > 1 else "A"; lo, hi = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (.95, 1.25); u = pd.read_parquet(D + f"share_{V}.parquet"); h = pd.read_parquet(D + "hosts_n.parquet"); NH = h[h.M1.between(lo, hi)].n.sum(); u = u[u.M1.between(lo, hi) & u.p.notna()]; cf = 1 / u.usable_share.iloc[0]
    f = pd.read_csv("data/dynamics/dwd/final_25.csv"); n, x = f.n.values[:8], f.exp1.values[:8]; NW = 8273; Rm = parratio.run(host=(lo, hi))[0]; print(f"hosts {NH:.0f}, dark {u.p.sum() * cf:.0f}, R {Rm:.2f}"); A = np.array([.05, .1, .2, .35, .6, .85, 1.7, 2.8, 4., 7.]); d = np.histogram(u.a, A, weights=u.p)[0] * cf / NH / np.diff(np.log10(A)) * 100; print("parents, % of hosts per factor 10:", dict(zip([f"{i}-{j}" for i, j in zip(A[:-1], A[1:])], d.round(2)))); print("times R:", (d * Rm).round(2)); print("children:", (n / x).round(2))
    tot = u.p.sum() * cf / NH * 100 * Rm; a, Mg, Mo = draw(u, u.p.values); S = np.exp(np.linspace(-2, 2, 161))
    for r, p in RECS:
        af, mc, no = evolve(a, Mg, Mo, r, p); dn = np.histogram(af, E)[0] / len(af) * tot / np.diff(np.log10(E)); lam = dn * x; L = poisson.logpmf(n[None], np.maximum(S[:, None] * lam, 1e-3)).sum(1)
        out = []
        for sg in (.12, .35): q = L - .5 * (np.log10(S) / sg)**2; q0 = -.5 * (np.log10(S) / sg)**2; out.append(logsumexp(q) - logsumexp(q0))
        k = (af > .1) & (af < 2.8); k2 = (af > .1) & (af < .6); print("%-7s %.2f ln L %7.1f %7.1f | %s | inside 0.1 AU %.2f%% | younger %.2f, below 0.47: %.2f (0.1 to 2.8 AU)" % (r, p, *out, dn.round(2), (af < .1).mean() * tot, np.median(mc[k]) if k.any() else np.nan, (mc[k] < .47).mean() if k.any() else np.nan))
    print("best possible ln L (each bin free): %.1f" % poisson.logpmf(n, np.maximum(n, 1e-3)).sum())
    ch = np.cumsum((n / x * np.diff(np.log10(E)))[::-1])[::-1]; s = u.sort_values("a", ascending=False); cp = np.cumsum(s.p.values) * cf / NH * 100 * Rm; print("order kept: children outside a = x of white dwarfs <-> parents outside")
    for e, c in zip(E[:-1], ch): i = np.searchsorted(cp, c); print("   child %.2f AU: %.2f%%; parent %.2f AU" % (e, c, s.a.values[min(i, len(s) - 1)]), "(not enough parents)" if i >= len(s) else "")
    print("   all parents %.2f%%, left for closer than 0.1 AU: %.2f%%" % (cp[-1], cp[-1] - ch[0]))
