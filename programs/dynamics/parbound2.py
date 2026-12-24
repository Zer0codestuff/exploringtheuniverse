"""Goal G: the numbers of parbound.py side by side for R = 3.0 (frozen, 0.12 dex) and R measured (parR.py). No map assumed. -> bound.csv"""
import sys; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parfinal as F; n, x, E = F.n, F.x, F.E; dl = np.diff(np.log10(E)); r = pd.read_csv(F.D + "R.csv"); P = {V: F.parents(V) for V in "AB"}; s = pd.read_csv("nodes/white-dwarf-pairs-valley-at-1-au/masses.csv"); la = np.log(s.a[s.a.between(.1, .85)]).values; T = []
for nm in ("frozen 3.0", "measured 4.6"):
    g = np.random.default_rng(2); out = []
    for t in range(4000):
        u, NH = P["AB"[t % 2]]; u = u.iloc[g.integers(0, len(u), len(u))]; a = u.a.values; w = u.w.values / NH * 100 * np.exp(.08 * g.standard_normal()); k = np.argsort(a); a, w = a[k], w[k]; R = 3.0 * 10**(.12 * g.standard_normal()) if nm[0] == "f" else g.choice(r.R, p=r.w); c = g.gamma(n + .5) / x * dl; C = c[:4].sum(); cw = np.cumsum(w) * R; m = np.log(a); mc = g.choice(la, len(la)).mean(); i = min(max(np.searchsorted(cw, C), 1), len(a)); j = min(np.searchsorted(cw, max(cw[-1] - C, 0)), len(a) - 1)
        out.append((100 * (1 - min(cw[np.searchsorted(a, .85) - 1] / C, 1)), np.exp(np.average(m[:i], weights=w[:i]) - mc), np.exp(np.average(m[j:], weights=w[j:]) - mc), cw[-1], c.sum(), float(cw[-1] < C), w[(a > .85) & (a < 2.8)].sum() * R / c[4:6].sum()))
    o = pd.DataFrame(out, columns=["children 0.1-0.85 AU from beyond 0.85 AU, at least %", "smallest mean shrink", "largest mean shrink", "parents, % of white dwarfs", "children 0.1-7 AU, %", "chance of too few parents", "living over dead pairs, 0.85-2.8 AU"]); z = o.quantile([.0015, .025, .16, .5, .84, .975]).T.round(2); z["mean"] = o.mean().round(3); z["R"] = nm; T.append(z); print(nm); print(z.to_string())
pd.concat(T).to_csv(F.D + "bound.csv")
import parfinal2 as F2, itertools      # single recipes: planned (8 bins, no extra error) was first; here all four versions with the most favourable systematics
def chance(L, R, d0, sel, sb):
    y = np.maximum(L * R * np.exp(sb * g.standard_normal((20000, 8))), .05); f = (lambda n, l: F2.dev(n, l, sel)) if sb else (lambda n, l: F.dev(n, l, sel)); return max((f(g.poisson(y).astype(float), L[None])[0] >= d0).mean(), 5e-5)
best = {}
for V, my, sh, rad, wi in itertools.product("AB", F2.DY, (.7, 1., 1.4), (1., 1.4), (0., .3, .6)):
    F.g = np.random.default_rng(11); st = F.setup(*F.parents(V), F2.DY[my], sh, rad, wi)
    for rec, ps in F.GR.items():
        L = np.array([F.dens(st, F.final(st, rec, p)) for p in ps])
        for sb in (0, .15):
            for lab, sel in (("8 bins", np.arange(8)), ("inside 2.8 AU", np.arange(6))):
                d, k = (F2.dev(n, L, sel) if sb else F.dev(n, L, sel)); i = d.argmin()
                if d[i] < best.get((rec, sb, lab), (1e9,))[0]: best[rec, sb, lab] = (d[i], ps[i], F.RC * 10**F.SC[k[i]], L[i], sel)
for k, (d, p, R, L, sel) in best.items(): print("%-7s extra error %.2f, %-14s deviance %.1f, parameter %.2f, R %.1f, chance %.1e" % (*k, d, p, R, chance(L, R, d, sel, k[1])), flush=True)
