"""Goal G: final comparison with all systematics. Every recipe may choose the most favourable physics: free recipe parameter, R within its error, radius of contact (1 or 1.4 times the star: wind or tidal capture), envelope lost before contact on the AGB (0, 30, 60%),
mass law of the dying stars, a shift of the parent separations (0.7, 1, 1.4) between living and dying hosts, light test A or B. Goodness of fit = deviance of 8 (or the 6 inner) separation bins; its chance from made-up counts of the same model, refitted in R and the recipe parameter.
python parfinal.py"""
import sys, itertools; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parratio, parmodel as P; from dwdrecipe import rgb, agb, rl, RS
D = "data/dynamics/par/"; E = P.E; g = np.random.default_rng(11); f = pd.read_csv("data/dynamics/dwd/final_25.csv"); n, x = f.n.values[:8].astype(float), f.exp1.values[:8]; NP = 6000; RC, RS_ = 3.0, .12
def setR(c, s): global RC, RS_; RC, RS_ = c, s
def parents(V, lo=.95, hi=1.25):
    u = pd.read_parquet(D + ("share_J.parquet" if V == "A" else "share_JB.parquet")); c = pd.read_csv(D + f"calib_{V}.csv"); u["w"] = u.p * (c.true / c.counted).values[np.clip(np.digitize(u.Py, np.r_[c.P0, 9]) - 1, 0, 8)] / u.usable_share; u = u[u.M1.between(lo, hi)]; h = pd.read_parquet(D + "hosts_n.parquet"); return u, h.n[h.M1.between(lo, hi)].sum()
def dying(kind): m1, m2, w, _, _ = parratio.run(out=True, N=1_500_000, seed=5, **{"base": {}, "Smax2": dict(Smax=2.), "young": dict(tc=.6, slope=2., fexp=1.)}[kind]); return m2, w / w.sum()
def setup(u, NH, my, shift, rad, wind):
    k = g.choice(len(u), NP, p=u.w / u.w.sum()); a = u.a.values[k] * np.exp(.08 * g.standard_normal(NP)) * shift; Mg0 = my[0][g.choice(len(my[0]), NP, p=my[1])]; Mo = np.clip(u.m2.values[k], .45, 1.1); mc = P.contact(a / rad, Mg0, Mo); on = mc > .48; Mg = np.where(on, Mg0 - wind * (Mg0 - np.nan_to_num(mc, nan=.6)), Mg0)
    a2 = a * np.where(on, (Mg0 + Mo) / (Mg + Mo), 1); R = np.where(mc < .48, rgb(np.minimum(np.nan_to_num(mc, nan=.3), .47)), agb(np.nan_to_num(mc, nan=.6), Mg)) * RS; return dict(a0=a, a=a2, Mg0=Mg0, Mg=Mg, Mo=Mo, mc=mc, R=R, tot=u.w.sum() / NH * 100, no=np.isnan(mc))
def final(s, rec, p, qc=None):
    Mg, Mo, mc, R, ai = s["Mg"], s["Mo"], s["mc"], s["R"], s["a"]; M = Mg + Mo; q0, q = Mg / Mo, mc / Mo; al = lambda p: mc * Mo / 2 / (Mg * (Mg - mc) / (p * R) + Mg * Mo / 2 / ai); st = lambda: ai * (q0 / q)**2 * (1 + q0) / (1 + q) * np.exp(2 * (q - q0))
    if rec == "alpha": af = al(p)
    elif rec == "gamma": h = 1 - p * (Mg - mc) / M; af = np.nan_to_num(ai * np.where(h > 0, h, np.nan)**2 * (Mg * Mo)**2 / M * (mc + Mo) / (mc * Mo)**2, nan=1e-4)
    elif rec == "stable": af = st() * p
    else: af = np.where(q0 < qc, st(), al(p))
    mf = P.ifmr(s["Mg0"]); return np.where(s["no"], s["a0"] * (s["Mg0"] + Mo) / (mf + Mo), af)
SC = np.linspace(-1., 1., 201)
def dens(s, af): return np.histogram(af, E)[0] / len(af) * s["tot"] * x / np.diff(np.log10(E))
def dev(n, lam, sel): """deviance profiled over R; lam per unit R"""; l = np.maximum(lam[..., None, sel] * (RC * 10**SC)[:, None], .05); m = n[..., sel][..., None, :]; d = 2 * (l - m + np.where(m > 0, m * np.log(np.maximum(m, 1e-9) / l), 0)).sum(-1) + (SC / RS_)**2; k = d.argmin(-1); return d.min(-1), k
GR = {"alpha": np.geomspace(.1, 20, 24), "gamma": np.linspace(1., 2.4, 29), "stable": np.array([1., .85, .7, .55, .4, .3, .2])}; QC = [1.5, 2., 2.5, 3., 4.]
if __name__ == "__main__":
    r = pd.read_csv(D + "R.csv").sort_values("R"); lq = np.interp([.16, .5, .84], np.cumsum(r.w), np.log10(r.R)); setR(10**lq[1], max((lq[2] - lq[0]) / 2, .1)); print("R %.2f, width %.2f dex" % (RC, RS_)); print("children", n, "\ndensity", (n / x).round(2))
    for V in "AB":
        u, NH = parents(V); A = np.array([.1, .2, .35, .6, .85, 1.2, 1.7, 2.8, 4., 5.1]); h = np.histogram(u.a, A, weights=u.w)[0]; e2 = np.sqrt(np.histogram(u.a, A, weights=u.w**2)[0] + (.08 * h)**2); dl = np.diff(np.log10(A)); print("light test", V, "white dwarfs %.0f of %d hosts" % (u.w.sum(), NH)); print("  % per factor 10 of hosts", (100 * h / NH / dl).round(3), "\n   +-", (100 * e2 / NH / dl).round(3), "\n   times R", (100 * h / NH / dl * RC).round(2))
    out = []; full = np.arange(8); inn = np.arange(6)
    for V, my, sh, rad, wi in itertools.product("AB", ("base", "Smax2", "young"), (.7, 1., 1.4), (1., 1.4), (0., .3, .6)):
        g = np.random.default_rng(11); s = setup(*parents(V), dying(my) if (my,) not in globals().setdefault("DY", {}) else DY[(my,)], sh, rad, wi); DY.setdefault((my,), dying(my))
        for rec, ps in GR.items():
            L = np.array([dens(s, final(s, rec, p)) for p in ps])
            for nm, sel in (("all", full), ("inner", inn)): d, k = dev(n, L, sel); i = d.argmin(); out.append(dict(rec=rec, V=V, my=my, shift=sh, rad=rad, wind=wi, bins=nm, p=ps[i], dev=d[i], R=RC * 10**SC[k[i]], lam=L[i].tolist()))
        for qc in QC:
            L = np.array([dens(s, final(s, "mix", p, qc)) for p in GR["alpha"]])
            for nm, sel in (("all", full), ("inner", inn)): d, k = dev(n, L, sel); i = d.argmin(); out.append(dict(rec=f"stable below q {qc}, else alpha", V=V, my=my, shift=sh, rad=rad, wind=wi, bins=nm, p=GR["alpha"][i], dev=d[i], R=RC * 10**SC[k[i]], lam=L[i].tolist()))
    o = pd.DataFrame(out); o.to_parquet(D + "final.parquet"); g = np.random.default_rng(12)
    for nm, sel in (("all", full), ("inner", inn)):
        print(nm, "separation bins"); w = o[o.bins == nm]
        for rec, z in w.groupby("rec", sort=False):
            b = z.loc[z.dev.idxmin()]; st = z[(z.V == "A") & (z.my == "base") & (z["shift"] == 1) & (z.rad == 1) & (z.wind == 0)].iloc[0]; lam = np.array(b.lam); R = b.R * np.ones(20000); m = g.poisson(np.maximum(lam * R[:, None], .05)); dd = dev(m, lam[None], sel)[0]; pv = max((dd >= b.dev).mean(), 1e-5); print("  %-32s standard dev %.0f (p=%.2f) | best of %d variants dev %.1f, parameter %.2f, R %.1f, %s %s shift %.1f radius %.1f wind %.1f; chance %.1e; model %s" % (rec, st["dev"], st.p, len(z), b.dev, b.p, b.R, b.V, b.my, b["shift"], b.rad, b.wind, pv, (lam * b.R).round(1)))
