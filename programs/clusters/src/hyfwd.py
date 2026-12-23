"""Round 5 goal 1 (a): chance that the whole chain finds a black hole + star pair. hyfwd.py [number]"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import hyabc as A, hybh as Y, hylim as L
n = int(sys.argv[1]) if len(sys.argv) > 1 else 400; t = Y.table(); nf = ((t.r < 12) & (t.dv > 3)).sum(); m = t[(t.dv < 3) & (t.r < 12) & t.solution_type.isna() & ~t.acc.astype(bool)]; g = np.random.default_rng(7); ID = pd.read_parquet(Y.D + "hyinj.parquet"); print("injection columns", list(ID.columns)[:12])
MB = np.array([.2, .4, .7, 1.2, 2.]); N = 1500000; W = {}
def bank(b):
    if b not in W: h = np.random.default_rng(3); W.clear(); W[b] = (A.sims(N, 10., b, 2, 5000, 1), A.sims(N, np.exp(h.uniform(np.log(.08), np.log(b), N)), b, 1, 1000, 2))
    return W[b]
q = m.sample(n, replace=True, random_state=2).reset_index(drop=True); lp = g.normal(3, 1, n); q["a"] = ((10 + q.m1) * 100 ** lp) ** (1 / 3); q["b"] = MB[np.abs(np.log(MB[None] / q.m1.values[:, None])).argmin(1)]; R = []
for z in q.sort_values("b").itertuples():
    S = A.sims(1, 10., z.m1, z.a * .9999, z.a, int(z.Index) + 1000)[0]; pull = np.exp(S[0]) * z.plx; sg = max(z.g7 / max(z.sg7, .01), .008); seen = pull > max(4 * sg, .05); o = dict(a=z.a, lp=np.log10(np.sqrt(z.a ** 3 / (10 + z.m1))), g=z.g, m1=z.m1, pull=pull, v=np.hypot(S[3], S[4]), seen=seen, ro=np.nan, rf=np.nan)
    if seen:
        p = np.exp(S[0]); er = np.hypot(.5, 2 * z.radial_velocity_error) if np.isfinite(z.radial_velocity_error) else np.nan; s = np.array([max(.15, sg / pull), max(.1 * p, .3 * sg / z.plx), max(.1 * p, .3 * sg / z.plx), .5, .5, er]); x = S + g.normal(size=6) * np.array([sg / pull, s[1] * .5, s[2] * .5, .35, .35, er if er == er else 0]); x[5] = x[5] if er == er else np.nan; B, C = bank(z.b); lb, lc = A.like(B, x, s)[0], A.like(C, x, s)[0]; o["ro"] = np.log10((lb + 1e-30) / (lc + 1e-30))
        k = 3 if er == er else 2; x2 = x.copy(); x2[3:] = np.nan; v2 = (x[3:3 + k] ** 2).sum(); lf = A.like(C, x2, s)[0] * np.exp(-.5 * v2 / 27 ** 2) / ((2 * np.pi) ** (k / 2) * 900 * (20 if k == 3 else 1)) * (2 * np.pi) ** (k / 2); o["rf"] = np.log10((lb + 1e-40) / (lf + 1e-40) / nf)
    R.append(o)
R = pd.DataFrame(R); R["found"] = R.seen & (R.ro > 1) & (R.rf > 0); R.to_parquet(Y.D + "hyfwd.parquet"); f = lambda k: "%.2f" % R[k].mean(); print("pairs", n, "pull seen", f("seen"), "ratio above 10", ((R.ro > 1)).mean().round(3), "candidate", f("found"), "+-", round((R.found.mean() * (1 - R.found.mean()) / n) ** .5, 3)); print(R.groupby(pd.cut(R.a, [0, 20, 50, 100, 200, 300, 450, 700, 1e6]))[["seen", "found"]].agg(["mean", "size"]).round(2).to_string()); print("period peak 100 yr / 10,000 yr:", [round(np.average(R.found, weights=np.exp(-.5 * ((R.lp - c) ** 2 - (R.lp - 3) ** 2))), 2) for c in (2, 4)])
