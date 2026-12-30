"""Audit of second-black-hole-does-not-light-up: own forward model. True distance r: n(r) ~ dt/dr f(r), dt/dr ~ r^-0.55 (Chen et al. 2512.16844, fig. 7 and 8), seen in projection P(R|r) = R / (r sqrt(r^2 - R^2)).
Expected close pairs = physical wide pairs / (seen wide share) * (seen close share). Errors: Poisson on 36, chance stars, binomial share, efficiencies."""
import numpy as np, pandas as pd
g = np.random.default_rng(1); KPC = 8.37       # kpc per arcsec at z = 2.1 (Planck)
N = 400000
def seps(f, sink=.55, lo=.3, hi=30.):
    """projected distances (kpc) and weights; r log-uniform"""
    r = np.exp(g.uniform(np.log(lo), np.log(hi), N * 4)); w = r ** (1 - sink) * f(r); return r * np.sqrt(1 - g.random(len(r)) ** 2), w      # sin of a random inclination
def ratio(f, wide=(.3, 1.5), sink=.55, e_mid=.63, e_close=.72, hi=30.):
    R, w = seps(f, sink, hi=hi); R = R / KPC; c = w[(R > .06) & (R < .2)].sum() * e_close; m = (R > wide[0]) & (R < wide[1]); ew = np.where(R < .5, e_mid, 1.); return c / (w[m] * ew[m]).sum()
LAWS = {"r^-1.2 as printed": lambda r: r ** -1.2, "r^-1 as printed": lambda r: 1 / r, "r^-1.2, f0 = .49 at 3 kpc, never above 1": lambda r: np.minimum(.49 * (r / 3) ** -1.2, 1), "r^-1, f0 = .49, never above 1": lambda r: np.minimum(.49 * (r / 3) ** -1., 1), "r^-1.8 (L2 > 1e44, f0 .015), never above 1": lambda r: np.minimum(.015 * (r / 3) ** -1.8, 1), "r^-1.2, flat below 3 kpc (end of the fit)": lambda r: np.maximum(r, 3.) ** -1.2, "r^-1, flat below 3 kpc": lambda r: 1 / np.maximum(r, 3.), "equal": lambda r: r ** 0.}
CASES = {"0.3-1.5": ((.3, 1.5), 36, 6.6), "0.5-1.5": ((.5, 1.5), 32, 6.4), "0.3-0.9": ((.3, .9), None, None)}
def chance(q, n, ch, a=6, b=11, k=4, prior=.5, m=200000):
    """probability of k or fewer; Jeffreys priors"""
    s = g.beta(a + prior, b + prior, m); lam = np.maximum(g.gamma(n + .5, 1, m) - g.gamma(ch * 16, 1 / 16, m), 0); mu = lam * s * q * g.normal(1, .1, m).clip(.6); return np.median(mu), np.percentile(mu, [16, 84]), (g.poisson(mu) <= k).mean()
if __name__ == "__main__":
    d = pd.read_csv("nodes/second-black-hole-does-not-light-up/data/wide_pairs.csv"); d["dG"] = d.G2 - d.G1; s = d[d.still & ~d.noinfo]; print("still pairs:", len(s), "| with fainter one > 20% of light:", (10 ** (-.4 * s.dG) / (1 + 10 ** (-.4 * s.dG)) > .2).sum()); s = s[10 ** (-.4 * s.dG) / (1 + 10 ** (-.4 * s.dG)) > .2]; print(np.histogram(s.sep, [0, .3, .5, .7, .9, 1.1, 1.3, 1.5, 2]), "chance", s.leak.sum() if "leak" in s else "", "chance of all below", d[(d.sep > .3) & (d.sep < 1.5)].leak.sum(), d[(d.sep > .3) & (d.sep < .9)].leak.sum())
    n9, c9 = ((s.sep > .3) & (s.sep < .9)).sum(), d[(d.sep > .3) & (d.sep < .9)].leak.sum(); print("0.3-0.9:", n9, c9)
    for nm, f in LAWS.items():
        for cs, (rg, n, ch) in CASES.items():
            if n is None: n, ch = n9, c9
            q = ratio(f, rg); m, (lo, hi), p = chance(q, n, ch); print(f"{nm:45s} {cs}: close/wide {q:.2f}, expected {m:.1f} ({lo:.1f} to {hi:.1f}), P(<=4) {p:.3f}, P(<=3) {chance(q, n, ch, k=3)[2]:.3f}")


def second():
    """completeness from the artificial pairs, main case 0.3 to 0.9 arcsec, where the law passes 100%, share of physical pairs against separation"""
    N = "nodes/second-black-hole-does-not-light-up/data/"; d = pd.read_csv(N + "injected_pairs.csv"); d = d[d.D.between(60, 200) & (d.f > .2)]; ok = ((d.amp > .5) & (d.pair > 150) & (d.pair - d.blur > 50) & (d.rchi < 2) & d.sep.between(60, 200) & (d.fit_f > .2)).values; Q = pd.read_csv(N + "quasars.csv.gz").G.values
    gb = np.array([14, 18, 18.7, 19.3, 19.7, 20.1]); wq = np.histogram(Q, gb)[0] / len(Q); print("artificial pairs", len(d), "pass, raw", ok.mean().round(3))
    for nm, c, b in (("separation", d.D, [60, 80, 100, 130, 160, 200]), ("share of the fainter", d.f, [.2, .25, .3, .4, .5]), ("G", d.G, gb)): print(" ", nm, [(f"{lo}-{hi}", int(((c >= lo) & (c < hi)).sum()), round(ok[(c >= lo) & (c < hi)].mean(), 2)) for lo, hi in zip(b, b[1:])])
    w = pd.read_csv(N + "wide_pairs.csv"); w = w[w.still & w.sep.between(.3, 1.5)]; fw = 1 / (1 + 10 ** (.4 * (w.G2 - w.G1).abs())); fb = [.2, .25, .3, .4, .501]; wf = np.histogram(fw, fb)[0] / len(fw); print("  shares of the wide pairs", wf.round(2), "in", fb)
    i, j = np.digitize(d.G, gb) - 1, np.digitize(d.f, fb) - 1; W = (wq / np.maximum(np.bincount(i, minlength=5), 1))[i] * (wf / np.maximum(np.bincount(j, minlength=4), 1))[j] / d.D.values; e = (W * ok).sum() / W.sum(); B = []
    for _ in range(500): k = g.integers(len(d), size=len(d)); B.append((W[k] * ok[k]).sum() / W[k].sum())
    print("  weighted to G and shares of the real list, flat in log separation: %.2f +- %.2f" % (e, np.std(B)))
    # main case 0.3 to 0.9: 17 still pairs, stars by the leak of the pairs with full motion
    a = pd.read_csv(N + "wide_pairs.csv"); q = a[a.sep.between(.3, .9) & ~a.noinfo]; ch = q.leak.sum() * 6.6 / a[a.sep.between(.3, 1.5) & ~a.noinfo].leak.sum(); n = int((a.still & a.sep.between(.3, .9)).sum()); print(f"0.3 to 0.9: {n} pairs, {ch:.1f} by chance")
    for nm, f in LAWS.items():
        r = []
        for em in (.26, .63, 1.): x = ratio(f, (.3, .9), e_mid=em, e_close=e); m, l, p = chance(x, n, ch); r.append(f"{m:.1f} ({l[0]:.1f}-{l[1]:.1f}) P4 {p:.3f} P3 {chance(x, n, ch, k=3)[2]:.3f}")
        print(f"  {nm:45s}", " | ".join(r))
    for f0, al in ((.49, 1.2), (.49, 1.), (.66, 1.1), (.25, 1.5), (.015, 1.8)): print(f"  f0 {f0}, r^-{al}: 100% reached at {3 * f0 ** (1 / al):.2f} kpc; at 0.5 kpc {f0 * 6 ** al:.2f}")
    for nm in list(LAWS)[:2]: R, W = seps(LAWS[nm]); k = (R / KPC > .06) & (R / KPC < .2); z = W * np.maximum(W, 0) ** 0; r_ = None
    r = np.exp(g.uniform(np.log(.3), np.log(30), 2000000)); R = r * np.sqrt(1 - g.random(len(r)) ** 2) / KPC; k = (R > .06) & (R < .2)
    for al in (1.2, 1.): W = r ** (.45 - al); print(f"  r^-{al}: share of the expected close pairs with true distance below 1.66 kpc {W[k & (r < 1.66)].sum() / W[k].sum():.2f}, below 3 kpc {W[k & (r < 3)].sum() / W[k].sum():.2f}")
    # published identity of the pairs of the wide list (papers in LOG.md): 1 physical, 0 lens
    P = [(.46, 1), (.753, 1), (.59, 0), (.832, 0), (.838, 0), (1.13, 1), (1.31, 0), (1.284, 0), (1.155, 0), (1.392, 0), (1.486, 0), (1.49, 0)]; s = np.array(P); print("  wide list, published identity: below 0.9:", int(s[s[:, 0] < .9, 1].sum()), "of", (s[:, 0] < .9).sum(), "physical; 0.9 to 1.5:", int(s[s[:, 0] > .9, 1].sum()), "of", (s[:, 0] > .9).sum())
if __name__ == "__main__": second()
