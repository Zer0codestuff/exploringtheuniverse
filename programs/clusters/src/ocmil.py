"""Independent test with photometric binary fractions (Milone+ 2012, 59 clusters): step at 2.8e5 Msun of birth mass, or smooth line? And do their fractions follow my companion rates cluster by cluster?"""
import sys, re, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import gctab as gt, ocstep as S; from scipy.optimize import minimize; from scipy.stats import poisson, spearmanr
def read():
    O = {}; n = None
    for l in open("data/clusters/lit/m12/ms.tex", errors="ignore"):
        if "samp" not in l and "WFC field" not in l: continue
        a = l.split("&"); h = a[0].strip()
        if h and not h.startswith("$"): n = {"ARP 2": "Arp_2", "E 3": "E_3", "E3": "E_3", "PALOMAR 1": "Pal_1", "PALOMAR 12": "Pal_12", "TERZAN 7": "Ter_7", "TERZAN 8": "Ter_8", "LYNGA 7": "Lynga_7"}.get(h.upper(), h.replace("NGC 0", "NGC ").replace(" ", "_"))
        k = "core" if r"C}$ sample" in l else "mid" if "C-HM" in l else "out" if "oHM" in l else "all"; m = re.search(r"([\d.]+)\$\\pm\$([\d.]+)", a[2] if len(a) > 2 else "")
        if m: O.setdefault(n, {})[k] = float(m[1]); O[n]["e" + k] = float(m[2])
    return pd.DataFrame(O).T
if __name__ == "__main__":
    d = read(); t = gt.load(); t["name"] = t.name; t = t.set_index("name"); d["mini"] = 10 ** t.lMini.reindex(d.index); d["M"] = t.M.reindex(d.index); print(len(d), "clusters, without mass:", list(d.index[d.mini.isna()])); d = d[d.mini.notna()]
    def fit(z, k, x, mod):
        y, e, X = z[k].values, z["e" + k].values, np.log10(z[x].values)
        def nl(p): m = 10 ** (p[0] + p[1] * (X - 5.7)) if mod == "pow" else np.where(X < np.log10(cut), 10 ** p[1], 10 ** p[0]); V = e ** 2 + (np.exp(p[2]) * m) ** 2; return .5 * (np.log(V) + (y - m) ** 2 / V).sum()
        r = min((minimize(nl, [-1.5, b, l], method="Nelder-Mead", options=dict(maxiter=4000)) for b in (-.5, -1) for l in (-1, -.3)), key=lambda r: r.fun); h = .02; q = r.x.copy(); s = 1 / np.sqrt(max((nl(q + [0, h, 0]) + nl(q - [0, h, 0]) - 2 * r.fun) / h ** 2, 1e-9)); return r, s
    for k in ("mid", "core", "all"):
        z = d[d[k].notna() & (d[k] > 0)]
        for x, cut in (("mini", 2.5e5), ("M", 4.3e4)):
            a, s = fit(z, k, x, "pow"); b, _ = fit(z, k, x, "step"); hi = z[z[x] > cut]; c, sc = fit(hi, k, x, "pow"); print(f"{k:4s} {x:4s} n {len(z)} below cut {(z[x]<cut).sum()} {list(z.index[z[x]<cut])} | power {a.x[1]:.2f} +- {s:.2f} scatter {np.exp(a.x[2]):.2f} -lnL {a.fun:.1f} | step {10**b.x[1]:.3f} -> {10**b.x[0]:.3f} scatter {np.exp(b.x[2]):.2f} -lnL {b.fun:.1f} | slope above cut {c.x[1]:.2f} +- {sc:.2f}")
    o, g, rf = S.tables(); g = g.set_index("name"); g["exp"] = g.ec * rf; g["f"] = d.mid; g["fa"] = d["all"]; h = g[g.f.notna() & (g.f > 0)]; print("clusters in both", len(h), "pairs", h.kc.sum(), "expected", h.exp.sum().round(1))
    for nm, q in (("all", h), ("without M71", h.drop("NGC_6838"))):
        f = lambda p: -poisson.logpmf(q.kc, q.exp * np.exp(p[0]) * (q.f / .04) ** p[1] + q.bc).sum(); r = minimize(f, [-2, 1], method="Nelder-Mead"); r0 = minimize(lambda p: f([p[0], 0]), [-2.], method="Nelder-Mead"); H = (f(r.x + [0, .05]) + f(r.x - [0, .05]) - 2 * r.fun) / .05 ** 2; print(f"{nm}: my rate ~ f_phot^{r.x[1]:.2f} +- {1/np.sqrt(H):.2f}, 2 dlnL {2*(r0.fun-r.fun):.1f} against no relation")
        u = lambda p: -poisson.logpmf(q.kc, q.exp * np.exp(p[0]) * (q.mini / 5e5) ** p[1] + q.bc).sum(); w = minimize(u, [-2, 0], method="Nelder-Mead"); print(f"     my rate ~ birth mass^{w.x[1]:.2f}, 2 dlnL {2*(r0.fun-w.fun):.1f}")
    print(h[h.exp > 2.4].sort_values("f")[["f", "fa", "kc", "exp", "mini"]].round(3).to_string())
    print("-- old clusters only: without Pal 1, Pal 12, Ter 7, Arp 2"); z = d.drop(["Pal_1", "Pal_12", "Ter_7", "Arp_2"])
    for k in ("mid", "all"):
        y = z[z[k] > 0]; cut = 2.5e5; a, s = fit(y, k, "mini", "pow"); b, _ = fit(y, k, "mini", "step"); lo = y[y.mini < cut]; hi = y[y.mini > cut]; print(k, "n", len(y), f"power {a.x[1]:.2f} +- {s:.2f} -lnL {a.fun:.1f}, step -lnL {b.fun:.1f}; light", dict(lo[k].round(3)), "median of heavy", hi[k].median(), "spearman %.2f p %.1g" % spearmanr(y[k], y.mini))
