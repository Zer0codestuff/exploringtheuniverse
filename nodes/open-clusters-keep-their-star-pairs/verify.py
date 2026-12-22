"""Re-derive the headline numbers of this node. Needs numpy, scipy, pandas, pyarrow, numba, datafusion.
 default (about 10 minutes): rates and model comparison from the per-star tables, then the raw Gaia DR4 epochs of every searched giant of M71 and M4, of 200 pairs and of 200 other stars of the open cluster samples are
 fetched from the public bulk files, the statistic is recomputed, and artificial orbits are put into the 200 other stars again.  --quick: tables only."""
import os, sys, numpy as np, pandas as pd
from scipy.optimize import minimize; from scipy.stats import binom, poisson, gamma
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); DEX = 3.0
T = pd.read_csv(H + "/open_stars.csv.gz"); O = pd.read_csv(H + "/open_clusters.csv"); S = pd.read_csv(H + "/globular_stars.csv.gz"); G = pd.read_csv(H + "/globular_clusters.csv"); F = pd.read_csv(H + "/halo_field.csv").iloc[0]; rf = (F.pairs - F.false) / F.exposure
rule = lambda d: ((d.T7 > 35) | ((d.To > 45) & ~(((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015)))) & (d.s2 < 2.5) & (d.A < 1.3)
def agg(g): z = g[g.exposure.notna()]; return g.det.sum(), (z.exposure * z.stay.fillna(1)).sum() * len(g) / max(len(z), 1)
A = {}
for (i, c, r), g in T.groupby(["ID", "cls", "role"]): A.setdefault((i, c), {})[r] = agg(g)
O["kc"], O["ec"] = zip(*[A[k][1] for k in zip(O.ID, O.cls)]); O["kf"], O["ef"] = zip(*[A[k][0] for k in zip(O.ID, O.cls)])
Z = S.groupby("cluster").agg(n=("det", "size"), kc=("det", "sum"), i=("inj", lambda x: (x > 0).sum()), fl=("flips", "sum"), fd=("flips_det", "sum")); Z["ec"] = (DEX * S.inj_found / S.inj.where(S.inj > 0)).groupby(S.cluster).sum() * Z.n / Z.i; Z["bc"] = Z.fd / Z.fl * Z.n; G = G.merge(Z[["kc", "ec", "bc"]], left_on="name", right_index=True); G["exp"] = G.ec * rf
def lnl(R, o): m = o.ec / o.ef * ((1 - o.contamination) * R + o.contamination); return binom.logpmf(o.kc, o.kc + o.kf, m / (1 + m)).sum()
def lng(R, g): return poisson.logpmf(g.kc, g.exp * R + g.bc).sum()
def ci(L, x): L = np.array([L(v) for v in x]); L -= L.max(); return "%.2f (95%% %.2f to %.2f)" % (x[L.argmax()], *x[L > -1.92][[0, -1]])
op = lambda o: ci(lambda v: lnl(v, o), np.geomspace(.02, 8, 1200)); gl = lambda g: ci(lambda v: lng(v, g), np.linspace(1e-6, 3, 3001))
print("1. open clusters: %d stars in clusters, %d pairs; %d matched field stars, %d pairs; companion rate relative to the field %s" % (T.role.sum(), T.det[T.role == 1].sum(), (T.role == 0).sum(), T.det[T.role == 0].sum(), op(O)))
print("   dwarfs", op(O[O.cls == "d"]), "| giants", op(O[O.cls == "g"]), "| contamination below 5 percent", op(O[O.contamination < .05]), "| older than 1 Gyr and above 3,000 Msun, giants", op(O[(O.age_gyr > 1) & (O.mass > 3000) & (O.cls == "g")]), "| above 10,000 Msun", op(O[O.mass > 1e4]))
for lo, hi in ((0, .1), (.1, .3), (.3, 1), (1, 3), (3, 10), (10, 30)): print("   density %4.1f to %4.1f Msun/pc3: %s" % (lo, hi, op(O[O.density.between(lo, hi)])))
print("2. globular clusters: %d giants, %d pairs, %.0f expected at the halo field rate, ratio %s" % (G.stars.sum(), G.kc.sum(), G.exp.sum(), gl(G)))
for lo, hi in ((1e5, 2e5), (2e5, 3.5e5), (3.5e5, 5e5), (5e5, 1e6), (1e6, 1e8)): g = G[G.initial_mass.between(lo, hi)]; print("   initial mass %.1e to %.1e Msun: %d pairs, %.1f expected, ratio %s" % (lo, hi, g.kc.sum(), g.exp.sum(), gl(g)))
for n in ("NGC_6838", "NGC_6121"): g = G[G.name == n]; print("   %s: %d giants, %d pairs, %.1f expected" % (n, g.stars.sum(), g.kc.sum(), g.exp.sum()))
z = lambda t: t.density.between(3, 60); print("3. same density today, 3 to 60 Msun/pc3: open %s, globular %s" % (op(O[z(O)]), gl(G[z(G)])), "| without M71 %d pairs, %.1f expected" % (lambda g: (g.kc.sum(), g.exp.sum()))(G[z(G) & (G.name != "NGC_6838")]))
O["age"] = O.age_gyr.fillna(1); G["age"] = 12.; print("4. one step in one property (-ln likelihood, lower is better)")
for v in ("density", "relaxation_myr", "vesc", "age", "mass", "initial_mass"):
    B = []
    for s in np.unique(np.r_[G[v][G.exp > .3], O[v].quantile(np.linspace(.05, 1, 25))]):
        f = lambda p: -lnl(np.where(O[v] >= s, np.exp(p[1]), np.exp(p[0])), O) - lng(np.where(G[v] >= s, np.exp(p[1]), np.exp(p[0])), G); r = minimize(f, [.2, -2], method="Nelder-Mead"); B.append((r.fun, s, *np.exp(r.x)))
    print("   %-15s step at %9.4g, ratio %.2f below and %.2f above, %.1f" % (v, *(lambda b: (b[1], b[2], b[3], b[0]))(min(B))))
# 5. encounters in clusters born with the mass-radius relation of Marks & Kroupa 2012, expanding by relaxation; three-body survival table
V = pd.read_csv(H + "/survival.csv"); trel = lambda M, r: .138 * np.sqrt(2 * M) * r ** 1.5 / (np.sqrt(.5 * 4.30091e-3) * np.log(np.maximum(.04 * M, 3))) * .9778e6
def left(M, t, s, col): r = .10 * M ** .13 * s; tau = trel(M, r) / .15; return np.interp(np.log(M / (4 / 3 * np.pi * r ** 3) * tau * (1 - 1 / (1 + t / tau))), np.log(V.X), V[col])
for v in (10, 20, 40):
    b = (1e9,); c = "left_%dkms" % v
    for s in np.geomspace(.4, 4, 40):
        a, d = left(O.initial_mass.values, O.age.values * 1e9, s, c), left(G.initial_mass.values, 12e9, s, c)
        for L in np.arange(1.1, 1.4, .03):
            for f0 in np.arange(0, .2, .01): b = min(b, (-lnl(L * (f0 + (1 - f0) * a), O) - lng(L * (f0 + (1 - f0) * d), G), s, L, f0))
    r = .1 * 3e5 ** .13 * b[1]; print("5. birth model, speeds of %d km/s: radius %.2f times the published relation (half-mass radius %.2f pc and %.1e stars per pc3 at 3e5 Msun), untouched share %.2f, -ln likelihood %.1f; M71 predicted %.2f" % (v, b[1], r, 3e5 / (4 / 3 * np.pi * r ** 3), b[3], b[0], b[2] * (b[3] + (1 - b[3]) * left(np.array([1.7378e5]), 12e9, b[1], c)[0])))
if "--quick" in sys.argv: sys.exit()
def orbit(t, th, D, M2, P, e, ph, ci, om, Om):
    a = M2 / (.8 + M2) ** (2 / 3) * P ** (2 / 3) / D; c, s, C, W = np.cos(om), np.sin(om), np.cos(Om), np.sin(Om); E = np.array([F_.ecc_E(2 * np.pi * (u / P - ph), e) for u in t]); X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    return a * (np.cos(th) * ((c * C - s * W * ci) * X + (-s * C - c * W * ci) * Y) + np.sin(th) * ((c * W + s * C * ci) * X + (-s * W + c * C * ci) * Y))
if __name__ == "__main__":
    import wb, fitlib as F_; T["D"] = 1 / (T.plx + .035).clip(lower=.02); U = T.drop_duplicates("source_id"); q = pd.concat([S[S.cluster.isin(["NGC_6838", "NGC_6121"])], U[U.det == 1].sample(200, random_state=1), U[(U.det == 0) & U.exposure.notna()].sample(200, random_state=1)]); E = wb.fetch(q.source_id, H + "/cache", int(os.environ.get("NPROC", 3))); N = dict(list(pd.read_csv(H + "/neighbours.csv.gz").groupby("source_id"))); R = []; J = []; r = np.random.default_rng(3)
    for t in q.itertuples():
        if t.source_id not in E: continue
        g = E[t.source_id]; gc = isinstance(t.cluster, str)
        if gc: g = g[~wb.mask(g, N.get(t.source_id))]
        else: g = g.assign(s=np.hypot(g.s, .02), bad=False)
        R.append(dict(source_id=t.source_id, set=t.cluster if gc else "open cluster samples", tab=t.det, **wb.test(g, t.D)))
        if not gc and t.det == 0:
            for _ in range(10): P = np.exp(r.uniform(np.log(.4), np.log(400))); h = g.copy(); h["w"] = h.w + orbit(h.t.values, h.th.values, t.D, r.uniform(.1, .8), P, r.uniform(0, .95), r.uniform(), r.uniform(-1, 1), *r.uniform(0, 6.2832, 2)); J.append(dict(source_id=t.source_id, exposure=t.exposure, **wb.test(h, t.D)))
    R = pd.DataFrame(R); R["now"] = rule(R)
    for n, g in R.groupby("set"): print("6. raw epochs, %s: %d stars; pairs found again %d of %d, other stars that turn into pairs %d of %d" % (n, len(g), (g.now & (g.tab == 1)).sum(), (g.tab == 1).sum(), (g.now & (g.tab == 0)).sum(), (g.tab == 0).sum()))
    J = pd.DataFrame(J); J["ok"] = rule(J); print("7. artificial orbits put into raw epochs again: %.3f found, %.3f in the table (error %.3f)" % (J.ok.mean(), J.exposure.mean() / DEX, np.sqrt(J.ok.mean() / len(J))))
