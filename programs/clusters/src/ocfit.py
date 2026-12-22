"""Goal 1: companion rate relative to matched field stars against cluster properties, open clusters and globulars together.
Open clusters: conditional binomial of member and control detections (control rate drops out). Globulars: Poisson with the retrograde field rate."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocrate as R, compare as C, gctab as gt; from scipy.optimize import minimize; from scipy.stats import chi2, binom, poisson
G = 4.30091e-3
def trelax(M, r, m=.5): N = M / m; return .138 * np.sqrt(N) * r ** 1.5 / (np.sqrt(m * G) * np.log(np.maximum(.02 * N, 3))) * .9778              # Myr
def props(M, r): return dict(rho=.5 * M / (4 / 3 * np.pi * r ** 3), vesc=np.sqrt(2 * G * M / (.77 * r)), trh=trelax(M, r), mass=M)
def oc(cls=("dwarf", "giant"), P=(0, 99), f=R.O + "wide_oc.parquet", sd=None):
    s, d = sd if sd is not None else R.load(f); m = R.tab(s, d, P); m = m[m.cls.isin(cls)]; a = s[s.role == 2].groupby(["ID", "cls"]).area.sum(); c = pd.read_parquet(R.O + "clusters.parquet").set_index("ID"); O = []
    for (i, k), g in m.groupby(["ID", "cls"]):
        x, y = g[g.role == 1], g[g.role == 0]
        if len(x) < 8 or len(y) < 8: continue
        u, v = R.agg(x), R.agg(y); q = c.loc[i]; O.append(dict(ID=i, name=q.Name, type=q.Type, cls=k, n=len(x), kc=u[0], bc=u[3], ec=u[2], nf=len(y), kf=v[0], bf=v[3], ef=v[2], fc=min(a.get((i, k), 0) / len(x), .9), age=10 ** (q.logAge50 - 9), dist=q.dist50, **props(q.MassJ, 1.3 * q.r50Jpc)))
    return pd.DataFrame(O), m
def gc():
    c, _ = C.load(); F = pd.read_parquet("data/clusters/fieldall.parquet"); r = C.rate(F[F.vphi < 0]); rf = (r[0] - r[3]) / r[2]; t = gt.load().set_index("name"); O = []
    for n, g in c.groupby("cluster"):
        k, N, e, b = C.rate(g); q = t.loc[n]; O.append(dict(name=n, type="g", n=N, kc=k, bc=b, ec=e, age=12., dist=q.D * 1e3, **props(q.M, q.rhm)))
    return pd.DataFrame(O), rf
def lnl(R_, o): m = o.ec / o.ef * ((1 - o.fc) * R_ + o.fc); return binom.logpmf(o.kc, o.kc + o.kf, m / (1 + m)).sum()
def lng(R_, g, rf): return poisson.logpmf(g.kc, g.ec * rf * R_ + g.bc).sum()
def comb(o):
    """pooled ratio with 68 and 95 percent likelihood interval"""
    o = o[(o.ec > 0) & (o.ef > 0) & o.fc.notna()]; g = np.geomspace(.02, 8, 600); L = np.array([lnl(x, o) for x in g]); L -= L.max(); return g[L.argmax()], *(np.r_[g[L > -.5][[0, -1]], g[L > -1.92][[0, -1]]])
if __name__ == "__main__":
    sd = R.load(); o, m = oc(sd=sd); g, rf = gc(); o.to_parquet(R.O + "ocfit.parquet"); g.to_parquet(R.O + "gcfit.parquet"); o["age"] = o.age.fillna(1)
    print("clusters x class", len(o), "members", o.n.sum(), "found", o.kc.sum(), "controls", o.nf.sum(), "found", o.kf.sum(), "false", o.bc.sum().round(1), o.bf.sum().round(1), "mean contamination", np.average(o.fc, weights=o.n).round(3)); m1 = m[m.role == 1]; print("share of injected detectable binaries inside the window", (m1.e * m1.keep).sum() / m1.e[m1.keep.notna()].sum())
    f = lambda x: "%.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)" % x; print("ALL open", f(comb(o)))
    for k in ("dwarf", "giant"): print(k, f(comb(o[o.cls == k])))
    for v, E in (("rho", [0, .1, .3, 1, 3, 10, 30, 1e9]), ("vesc", [0, .5, 1, 1.5, 2, 3, 4, 99]), ("trh", [0, 30, 60, 100, 200, 400, 1e9]), ("mass", [0, 100, 300, 1000, 3000, 1e4, 1e9]), ("age", [0, .03, .1, .3, 1, 3, 20]), ("dist", [0, 300, 600, 1000, 1500, 2500, 9999])):
        print("--", v)
        for lo, hi in zip(E[:-1], E[1:]):
            z = o[o[v].between(lo, hi)]
            if len(z) > 1: print(f"   {lo:7.4g} {hi:7.4g} clusters {z.ID.nunique():4d} members {z.n.sum():6d} found {z.kc.sum():5d}  ratio", f(comb(z)))
    print("-- globulars, relative to the retrograde field"); 
    for lo, hi in ((0, 30), (30, 100), (100, 300), (300, 1000), (1000, 1e9)): z = g[g.rho.between(lo, hi)]; print(f"   rho {lo:5g} {hi:7g} clusters {len(z)} stars {z.n.sum()} found {z.kc.sum()} ratio {(z.kc.sum()-z.bc.sum())/z.ec.sum()/rf:.2f} +- {np.sqrt(max(z.kc.sum(),1))/z.ec.sum()/rf:.2f}")
    # frozen test: power law of the ratio with each predictor, open clusters alone and with globulars; step alternative
    def lin(v, use, kind="pow"):
        x = np.log10(o[v]); xg = np.log10(g[v]); R_ = (lambda p, x: np.exp(p[0] + p[1] * (x - 1))) if kind == "pow" else (lambda p, x: np.where(x > p[2], np.exp(p[1]), np.exp(p[0])))
        nl = lambda p: -(lnl(R_(p, x), o) if "o" in use else 0) - (lng(R_(p, xg), g, rf) if "g" in use else 0)
        if kind == "pow": r = min((minimize(nl, [a, b], method="Nelder-Mead") for a in (0, -.5) for b in (0, -.5)), key=lambda z: z.fun); h = .02; H = (nl(r.x + [0, h]) + nl(r.x - [0, h]) - 2 * r.fun) / h ** 2; return r.x, r.fun, 1 / np.sqrt(max(H, 1e-9))
        return min(((lambda r: (np.r_[r.x, s], r.fun))(minimize(lambda p: nl([p[0], p[1], s]), [0, -1.5], method="Nelder-Mead")) for s in np.quantile(np.r_[x, xg] if use == "og" else x, np.linspace(.03, .99, 60))), key=lambda z: z[1])
    n0 = minimize(lambda p: -lnl(np.exp(p[0]), o), [0.], method="Nelder-Mead").fun
    for v in ("rho", "vesc", "trh", "mass", "age"): x, F, s = lin(v, "o"); print(f"open only, {v:5s}: ratio ~ x^{x[1]/2.3026:.3f} +- {s/2.3026:.3f}, 2dlnL {2*(n0-F):.1f}, p {chi2.sf(max(2*(n0-F),0),1):.3g} (times 5 trials)")
    for v in ("rho", "vesc", "mass"): x, F, s = lin(v, "og"); y = lin(v, "og", "step"); print(f"open + globular, {v:5s}: power {x[1]/2.3026:.3f}, -lnL {F:.1f}; step at {10**y[0][2]:.3g} from {np.exp(y[0][0]):.2f} to {np.exp(y[0][1]):.2f}, -lnL {y[1]:.1f}")
