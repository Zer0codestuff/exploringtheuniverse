"""Goal K: the question turned round. Which change of the orbit (final / initial separation, s) leaves as few stripped white dwarfs as measured? Also common envelope with efficiency times binding (alpha*lambda), and separate factors for the first and second giant branch. Hosts 0.30 to 0.48."""
import sys; sys.argv = ["x", ".18"]
import cut_exp as E, numpy as np; from cut_exp import *
B = births(); OUT = {}
def setup(z, R0, tip=.47):
    m1, m2, P, w = B; mm, age, Rr, Ra, Re, mw, Lt = grid(z); i = lambda y: np.interp(m1, mm, y); w = w * np.clip(10 - np.exp(np.interp(m1, mm, np.log(age))), 0, None) / 10; rr, ra, wd = i(Rr), i(Ra), i(np.where(np.isfinite(mw), mw, np.nanmin(mw))); a = (P**2 * (m1 + m2))**(1 / 3); RL = a * egg(m1 / m2) * 215.03; mc = np.linspace(.16, tip, 300); rc = R0 * mc**4.5 / (1 + 4 * mc**4) + .5; core = np.interp(RL, rc, mc)
    rgb = (RL < rr) & (RL > 8) & (m1 < 2.1); hot = (RL < rr) & (m1 >= 2.1) & (RL > 8); agb = (RL >= rr) & (RL < ra); m = np.where(rgb, core, np.where(agb, np.clip(wd - .06 * np.clip(np.log(ra / RL), 0, 1), .5, None), wd)); m[hot] = np.interp(m1[hot], [2.1, 3, 4, 6], [.33, .42, .56, .9]); k = (w > 0) & (RL > 8); return [x[k] for x in (m1, m2, a, w, m, rgb, hot, agb, RL)]
def share(pf, m, w, lo, hi, P0, P1): b = (pf > P0) & (pf < P1); c, n = w[b & (m > lo) & (m < hi)].sum(), w[b & (m > .52) & (m < .75)].sum(); return c / (c + n) if c + n > 0 else np.nan
W = ((.30, .47), (.36, .45)); BB = BINS[:2] + ((2, 3), (3, 5.5), (.3, 5.5))
for z, R0 in (("p0.00", 5500.), ("m0.50", 4400.)):
    m1, m2, a, w, m, rgb, hot, agb, RL = setup(z, R0); t = rgb | hot | agb; wide = a * (m1 + m2) / (m + m2); print(z, "| share of the stripped ones that come from parents above 2.1 suns", round(w[hot & (m > .3) & (m < .47)].sum() / w[(rgb | hot) & (m > .3) & (m < .47)].sum(), 3))
    for s in (1., .7, .5, .4, .35, .3, .25, .2, .15, .1): pf = KEP(np.where(t, s * a, wide), m + m2); print(f"  s = {s:4.2f}:", " | ".join(f"window {lo}-{hi} " + " ".join(f"{share(pf, m, w, lo, hi, *b):.2f}" for b in BB) for lo, hi in W))
    print("  second branch kept so that it lands here (factor sA), first branch factor sR, share at P 0.3 to 5.5 yr, 0.30 to 0.47")
    for sA in (1., .5, .3):
        print(f"    sA {sA}:", " ".join(f"sR {s}: {share(KEP(np.where(rgb | hot, s * a, np.where(agb, sA * a, wide)), m + m2), m, w, .30, .47, .3, 5.5):.2f}" for s in (1., .5, .4, .3, .25, .2, .15, .1)))
    for al in (.3, 1., 3., 10.):      # Webbink: G m1 menv / (lambda R) = alpha (G m m2 / 2 af - G m1 m2 / 2 ai)
        env = m1 - m; af = m * m2 / 2 / (m1 * env / (al * RL / 215.03) + m1 * m2 / 2 / a); pf = KEP(np.where(t, af, wide), m + m2); r = af[rgb] / a[rgb]; q = w[rgb]; o = np.argsort(r); md = r[o][np.searchsorted(np.cumsum(q[o]), q.sum() / 2)]; print(f"  common envelope alpha*lambda = {al}: median shrinking on the first branch {md:.3f}, share by period", " ".join(f"{share(pf, m, w, .30, .47, *b):.2f}" for b in BB))
