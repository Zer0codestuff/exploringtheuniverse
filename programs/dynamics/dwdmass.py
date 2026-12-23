"""Goal F: masses and cooling ages of both white dwarfs of each pair from total light (far ultraviolet to W2), parallax and the size of the light-centre orbit; Montreal cooling models (Bedard et al. 2020), hydrogen or helium atmosphere for each star.
Prior: masses flat 0.2 to 1.33, cooling ages flat to 12.5 Gyr, 25% helium. Sampler: differential evolution chains. dwdmass.py data name | sim n | single (positive control: single stars near the known mean mass)"""
from types import SimpleNamespace; import os, sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
D = "data/dynamics/dwd/"; TB = "data/dynamics/cool/t/"
MS = np.r_[np.arange(.20, 1.301, .05), 1.334]; LT = np.log10(np.r_[np.geomspace(2600, 60000, 160)])
COL = dict(U=24, G=37, BP=38, RP=39, FUV=40, NUV=41, J=9, K=11, W1=16, W2=17, AGE=-1)      # column of the numbers; the header has one word more (log g)
def load():
    Z = np.full((2, len(MS), len(LT), len(COL)), np.nan)
    for i, m in enumerate(MS):
        L = open(TB + (f"Table_Mass_{m:.2f}" if m < 1.33 else "Table_Mass_1.334")).read().split("\n"); h = -1; R = [[], []]
        for l in L:
            if "grid" in l: h += 1; continue
            x = l.split()
            if len(x) == 0 or x[0] == "Teff": continue
            R[h].append([float(v) for v in x])
        for k in (0, 1):
            r = np.array(sorted(R[k] or R[0])); lt = np.log10(r[:, 0])
            for j, c in enumerate(COL.values()): y = np.log10(np.maximum(r[:, c], 1)) if c == -1 else r[:, c]; Z[k, i, :, j] = np.where((LT >= lt[0]) & (LT <= lt[-1]), np.interp(LT, lt, y), np.nan)
    return Z
def header():
    h = open(TB + "Table_Mass_0.60").read().split("\n")[1].split(); return h
Z = load(); BN = [b for b in COL if b != "AGE"]; JA = list(COL).index("AGE"); MSK = np.array([j for j, b in enumerate(COL) if b != "AGE"])
def comp(m, lt, k):
    i = np.clip(np.searchsorted(MS, m) - 1, 0, len(MS) - 2); f = (m - MS[i]) / (MS[i + 1] - MS[i]); x = (lt - LT[0]) / (LT[1] - LT[0]); j = np.clip(x.astype(int), 0, len(LT) - 2); g = x - j; f, g = f[:, None], g[:, None]
    return (1 - f) * ((1 - g) * Z[k, i, j] + g * Z[k, i, j + 1]) + f * ((1 - g) * Z[k, i + 1, j] + g * Z[k, i + 1, j + 1]), ((1 - f) * (Z[k, i, j + 1] - Z[k, i, j]) + f * (Z[k, i + 1, j + 1] - Z[k, i + 1, j]))[:, JA] / (LT[1] - LT[0])
IG = list(COL).index("G")
def model(q):
    """q: m1, lt1, m2, lt2, h1, h2 (h > 0.75 helium)"""
    a, da = comp(q[:, 0], q[:, 1], (q[:, 4] > .75).astype(int)); b, db = comp(q[:, 2], q[:, 3], (q[:, 5] > .75).astype(int)); mg = -2.5 * np.log10(10**(-.4 * a[:, MSK]) + 10**(-.4 * b[:, MSK])); l2 = 10**(-.4 * b[:, IG]) / (10**(-.4 * a[:, IG]) + 10**(-.4 * b[:, IG])); M = q[:, 0] + q[:, 2]; A = np.abs(q[:, 2] / M - l2) * M**(1 / 3); t1, t2 = a[:, JA], b[:, JA]
    lp = np.log(np.maximum(np.abs(da), 1e-3)) + t1 * np.log(10) + np.log(np.maximum(np.abs(db), 1e-3)) + t2 * np.log(10); lp = np.where((t1 < np.log10(1.25e10)) & (t2 < np.log10(1.25e10)), lp, -np.inf); return mg, A, l2, t1, t2, lp
LO, HI = np.array([.2, LT[0], .2, LT[0], 0, 0]), np.array([1.333, LT[-1], 1.333, LT[-1], 1, 1])
def run(obs, err, A, eA, seed=0, nw=240, ns=5000, dark=False):
    """obs, err: absolute magnitudes in BN order (nan = not used)"""
    g = np.random.default_rng(seed); u = np.isfinite(obs); o, e = obs[u], err[u]
    def lnp(q):
        q = q.copy(); ok = ((q >= LO) & (q <= HI)).all(1); q = np.clip(q, LO + 1e-9, HI - 1e-9); mg, a, l2, t1, t2, lp = model(q); r = (mg[:, u] - o) / e; L = lp - .5 * np.minimum(r**2, 36).sum(1) - (.5 * ((a - A) / eA)**2 if np.isfinite(A) else 0); return np.where(ok & np.isfinite(L), L, -np.inf)
    q = g.uniform(LO, HI, (200000, 6)); L = lnp(q); T = 30.; p = np.exp((L - L.max()) / T); q = q[g.choice(len(q), nw, p=p / p.sum())] + g.normal(0, [.01, .003, .01, .003, .02, .02], (nw, 6)); L = lnp(q); out = []
    for s in range(ns):
        T = max(1, 30 * (1 - s / (.25 * ns))); i, j = g.integers(0, nw, (2, nw)); ga = np.where(g.random(nw) < .1, 1., g.uniform(.2, 1.1, nw)); n = q + ga[:, None] * (q[i] - q[j]) + g.normal(0, [.002, .0006, .002, .0006, .01, .01], (nw, 6)); fl = g.random(nw) < .1; n[fl, 4:] = g.random((fl.sum(), 2))
        sw = g.random(nw) < .05; r = q[g.integers(0, nw, nw)]; n[sw] = q[sw][:, [2, 3, 0, 1, 5, 4]]; L2 = lnp(n); k = np.log(g.random(nw)) < (L2 - L) / T; q[k] = n[k]; L[k] = L2[k]
        if s > .45 * ns and s % 20 == 0: out.append(q.copy())
    q = np.concatenate(out); mg, a, l2, t1, t2, lp = model(np.clip(q, LO + 1e-9, HI - 1e-9)); sw = l2 > .5       # star 1 = brighter one
    m1, m2, T1, T2, a1, a2, k1, k2 = [np.where(sw, y, x) for x, y in ((q[:, 0], q[:, 2]), (q[:, 2], q[:, 0]), (q[:, 1], q[:, 3]), (q[:, 3], q[:, 1]), (t1, t2), (t2, t1), (q[:, 4], q[:, 5]), (q[:, 5], q[:, 4]))]
    x2 = (((mg[:, u] - o) / e)**2).sum(1); return pd.DataFrame(dict(mb=m1, mf=m2, Tb=10**T1, Tf=10**T2, tb=10**(a1 - 9), tf=10**(a2 - 9), hb=k1 > .75, hf=k2 > .75, l=np.minimum(l2, 1 - l2) / np.maximum(l2, 1 - l2), x2=x2, A=a))
def observe(r, plx):
    dm = 5 * np.log10(plx / 100); g = lambda c: float(getattr(r, c, np.nan)) if getattr(r, c, None) is not None else np.nan; d = dict(U=(g("xp_u"), .06 if g("u_snr") > 25 else .12), G=(g("G"), .02), BP=(g("BP"), .025), RP=(g("RP"), .025), FUV=(g("FUV"), np.hypot(.15, g("e_fuv"))), NUV=(g("NUV"), np.hypot(.12, g("e_nuv"))), J=(g("j_m"), np.hypot(.04, g("j_cmsig"))), K=(np.nan, 1), W1=(g("w1mpro_pm"), np.hypot(.07, g("w1sigmpro_pm"))), W2=(np.nan, 1)); v = np.array([d[b][0] + dm for b in BN]); e = np.array([d[b][1] for b in BN]); e = np.where(np.isfinite(e), e, .3); return v, e
SUM = ("mb", "mf", "M", "q", "Tb", "Tf", "tb", "tf", "dt", "l", "myoung", "mold")
def summary(s):
    s["M"] = s.mb + s.mf; s["q"] = np.minimum(s.mb, s.mf) / np.maximum(s.mb, s.mf); y = s.tb < s.tf; s["myoung"] = np.where(y, s.mb, s.mf); s["mold"] = np.where(y, s.mf, s.mb); s["dt"] = (s.tb - s.tf).abs(); r = {}
    for c in SUM: r[c + "_lo"], r[c], r[c + "_hi"] = np.quantile(s[c], [.16, .5, .84])
    r["M_95lo"], r["M_95hi"] = np.quantile(s.M, [.05, .95]); r["pChan"] = (s.M > 1.38).mean(); r["x2"] = s.x2.min(); r["pHe"] = s.hb.mean(); r["pHe2"] = s.hf.mean(); return r
def one(a):
    r, seed = a; plx = r.plx; v, e = observe(r, plx); e = np.hypot(e, 2.17 * getattr(r, "eplx", .05) / plx) ; s = run(v, e, r.A, r.eA, seed); s.iloc[::7].to_parquet(D + f"mass/{r.source_id}.parquet"); return dict(source_id=r.source_id, nb=int(np.isfinite(v).sum())) | summary(s)
def sim(a):
    """fake pairs of known masses, same bands and errors as the real star r"""
    r, seed = a; g = np.random.default_rng(1000 + seed); v, e = observe(r, r.plx)
    while True:
        q = np.array([[g.normal(.6, .15), 0, g.normal(.6, .15), 0, g.random(), g.random()]]); q[0, [1, 3]] = g.uniform(np.log10(4500), np.log10(20000), 2); q[0, [0, 2]] = np.clip(q[0, [0, 2]], .3, 1.2); mg, A, l2, t1, t2, lp = model(q)
        if np.isfinite(lp[0]) and .1 < A[0] < .75 and mg[0][BN.index("G")] < 13.5: break
    A = A[0] * (1 + g.normal(0, r.eA / r.A)); s = run(np.where(np.isfinite(v), mg[0] + g.normal(0, e), np.nan), e, A, A * r.eA / r.A, seed); sw = l2[0] > .5; o = summary(s); return o | dict(i_mb=q[0, 2 if sw else 0], i_mf=q[0, 0 if sw else 2], i_M=q[0, 0] + q[0, 2], i_q=min(q[0, 0], q[0, 2]) / max(q[0, 0], q[0, 2]), i_l=min(l2[0], 1 - l2[0]) / max(l2[0], 1 - l2[0]))
def rows(o): return [SimpleNamespace(**d) for d in o.to_dict('records')]
def table(name):
    o = pd.read_parquet(D + ("pairs_all.parquet" if name == "all" else "pairs_ipd.parquet")); o = o[~o.red]; p = pd.read_parquet(D + f"phot_{name}.parquet"); o = o.drop(columns=[c for c in p if c in o and c != "source_id"]).merge(p, on="source_id"); x = o.n * (np.exp(np.minimum(2 * o.z / o.n, 20)) - 1); o["eA"] = o.A * np.sqrt(.03**2 + 1.5 / x + np.where(o.a > 2.8, .1, 0)**2); o["eplx"] = .05; return o
if __name__ == "__main__":
    from multiprocessing import Pool; h = header(); print([(b, h[c + 1]) for b, c in COL.items() if c > 0]); os.makedirs(D + "mass", exist_ok=True)
    with Pool(int(os.environ.get("N", 3))) as p:
        if sys.argv[1] == "data": o = table(sys.argv[2]); r = pd.DataFrame(p.map(one, [(x, i) for i, x in enumerate(rows(o))], chunksize=1)); r = r.merge(o[["source_id", "g", "plx", "P", "a", "e", "A", "eA", "z"]], on="source_id"); r.to_parquet(D + f"masses_{sys.argv[2]}.parquet")
        if sys.argv[1] == "sim": o = table("main").sample(int(sys.argv[2]), replace=True, random_state=3); r = pd.DataFrame(p.map(sim, [(x, i) for i, x in enumerate(rows(o))], chunksize=1)); r.to_parquet(D + "mass_sim.parquet"); print("total mass: inside the 68% range", ((r.i_M > r.M_lo) & (r.i_M < r.M_hi)).mean(), "half width", ((r.M_hi - r.M_lo) / 2).median(), "median offset", (r.M - r.i_M).median(), "scatter", (r.M - r.i_M).std(), "mass ratio inside", ((r.i_q > r.q_lo) & (r.i_q < r.q_hi)).mean(), "bright", ((r.i_mb > r.mb_lo) & (r.i_mb < r.mb_hi)).mean(), "pChan > 0.5:", (r.pChan > .5).sum(), "true above:", (r.i_M > 1.38).sum())
