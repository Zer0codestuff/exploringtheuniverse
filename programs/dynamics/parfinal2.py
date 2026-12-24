"""Goal G: second part of the final comparison: 15% free error per bin (shape of the parents, separations), lowest alpha lambda that still fits, critical mass ratio as a free number, and the masses of the younger white dwarf, which were not fitted. -> final2.out"""
import sys, itertools; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parfinal as F, parmodel as P; D = F.D; x, n, E = F.x, F.n, F.E; SB = .15
r = pd.read_csv(D + "R.csv").sort_values("R"); F.setR(float(np.interp(.5, np.cumsum(r.w), r.R)), .12)
def dev(n, lam, sel=slice(0, 8)):
    l = np.maximum(lam[..., None, sel] * (F.RC * 10**F.SC)[:, None], .05); m = n[..., sel][..., None, :]; d = np.zeros(np.broadcast_shapes(l.shape, m.shape))
    for _ in range(6): y = l * np.exp(d); d = d - (y - m + d / SB**2) / (y + 1 / SB**2)
    y = l * np.exp(d); v = (2 * (y - m + np.where(m > 0, m * np.log(np.maximum(m, 1e-9) / y), 0)) + (d / SB)**2).sum(-1) + (F.SC / F.RS_)**2; k = v.argmin(-1); return v.min(-1), k
AL = np.array([.1, .25, .5, .75, 1., 1.5, 2., 3., 5., 8., 12., 20.]); QC = np.arange(1., 4.01, .25); DY = {k: F.dying(k) for k in ("base", "Smax2", "young")}; m = pd.read_csv("nodes/white-dwarf-pairs-valley-at-1-au/masses.csv"); mb = [.1, .35, .85, 2.85]
def massmod(s, af): mc = np.where(s["no"], P.ifmr(s["Mg0"]), s["mc"]); return [np.median(mc[(af > a) & (af < b)]) if ((af > a) & (af < b)).sum() > 20 else np.nan for a, b in zip(mb[:-1], mb[1:])]
if __name__ == "__main__":
    best = {}; tab = np.full((len(QC), len(AL)), 1e9); info = {}; rec1 = {}
    for V, my, sh, rad, wi in itertools.product("AB", DY, (.7, 1., 1.4), (1., 1.4), (0., .3, .6)):
        F.g = np.random.default_rng(11); s = F.setup(*F.parents(V), DY[my], sh, rad, wi)
        for rec, ps in F.GR.items():
            L = np.array([F.dens(s, F.final(s, rec, p)) for p in ps]); d, k = dev(n, L); i = d.argmin()
            if d[i] < rec1.get(rec, (1e9,))[0]: rec1[rec] = (d[i], ps[i], F.RC * 10**F.SC[k[i]], L[i], (V, my, sh, rad, wi), massmod(s, F.final(s, rec, ps[i])))
        for a, q in enumerate(QC):
            L = np.array([F.dens(s, F.final(s, "mix", p, q)) for p in AL]); d, k = dev(n, L)
            for b in range(len(AL)):
                if d[b] < tab[a, b]: tab[a, b] = d[b]; info[a, b] = (F.RC * 10**F.SC[k[b]], L[b], (V, my, sh, rad, wi), massmod(s, F.final(s, "mix", AL[b], q)))
    np.set_printoptions(precision=2, suppress=True, linewidth=180); g = np.random.default_rng(12); print("younger star measured", [round(m.younger[m.a.between(a, b)].median(), 3) for a, b in zip(mb[:-1], mb[1:])])
    def chance(L, R, d0): y = np.maximum(L * R * np.exp(SB * g.standard_normal((20000, 8))), .05); return max((dev(g.poisson(y), L[None])[0] >= d0).mean(), 5e-5)
    for rec, (d, p, R, L, v, mm) in rec1.items(): print("%-7s dev %.1f chance %.1e, parameter %.2f R %.1f %s model %s younger %s" % (rec, d, chance(L, R, d), p, R, v, (L * R).round(1), np.round(mm, 2)))
    print("two channels: smallest deviance for critical mass ratio (rows) and alpha lambda (columns)\n        ", AL)
    for a, q in enumerate(QC): print("  %.2f  " % q, tab[a].round(1))
    for b in range(len(AL)): a = tab[:, b].argmin(); R, L, v, mm = info[a, b]; print("alpha lambda %.2f: best q %.2f dev %.1f chance %.1e R %.1f %s model %s younger %s" % (AL[b], QC[a], tab[a, b], chance(L, R, tab[a, b]), R, v, (L * R).round(1), np.round(mm, 2)))
