"""Round 9 evaluation. taileval.py check: injections, fakes, sums and forecast of the error (blind). taileval.py open: the real sides."""
import sys, json, glob, numpy as np, pandas as pd
from scipy.stats import poisson, norm
R = "data/clusters/r9/"; sec = np.load(R + "secret.npy"); g = np.linspace(-3, 3, 241)
def load(m):
    d = pd.DataFrame([json.loads(l) for f in sorted(glob.glob(R + "out_%s_[0-9].jsonl" % m)) for l in open(f)])
    for k in ("N", "B", "Bsd", "comp", "true"):
        if d[k].notna().all():
            v = np.array(d[k].tolist(), float); s = sec[d.id.values] == 1; v[s] = v[s][:, ::-1]; d[k + "l"], d[k + "t"] = v.T          # l leading, t trailing
    c = np.c_[d.compl, d.compt]; d["okc"] = (c.min(1) > .4) & (c.min(1) > .6 * c.max(1)); d["S"] = d.Nl + d.Nt - d.Bl - d.Bt; d["sg"] = d.S / np.sqrt(d.Bl + d.Bt + 1 + (d.Bsdl**2 + d.Bsdt**2) / 8); return d
def like(d):
    """likelihood of ln q for every cluster (rows) on the grid, largest over the total number"""
    out = []
    for r in d.itertuples():
        S = np.linspace(.2, 2.2, 160)[:, None] * max(r.S, 4) / (.5 * (r.compl + r.compt)); f = 1 / (1 + np.exp(-g)); L = poisson.logpmf(r.Nl, r.Bl + .3 + r.compl * S * f) + poisson.logpmf(r.Nt, r.Bt + .3 + r.compt * S * (1 - f)); L = L.max(0); out.append(np.exp(L - L.max()))
    return np.array(out)
def fit(P):
    """mean and own scatter of ln q: posterior means and errors"""
    mu = np.linspace(-1, 1, 201); ta = np.linspace(.01, .9, 60); LL = np.array([[np.log((P * norm.pdf(g, m, t)).sum(1) * (g[1] - g[0]) + 1e-300).sum() for m in mu] for t in ta]); W = np.exp(LL - LL.max()); pm, pt = W.sum(0) / W.sum(), W.sum(1) / W.sum(); m = (pm * mu).sum(); t = (pt * ta).sum(); return m, np.sqrt((pm * (mu - m)**2).sum()), t, np.sqrt((pt * (ta - t)**2).sum())
def show(l, d): m, e, t, et = fit(like(d)); print("%-46s clusters %3d stars %5d  ln q %+.3f +- %.3f  q %.3f  own scatter %.2f +- %.2f" % (l, len(d), d.S.sum(), m, e, np.exp(m), t, et), flush=True); return m, e
if __name__ == "__main__":
    if sys.argv[1] == "check":
        i = load("inj"); f = load("fake")
        for q in ("1.0", "1.7"): d = i[i.kind.str.endswith(q) & i.okc]; show("injected q %s (true %.3f)" % (q, d.truel.sum() / d.truet.sum()), d)
        F = f[f.okc]; print("fakes %d: leading N %d field %.1f | trailing N %d field %.1f | excess per fake %.2f +- %.2f and %.2f +- %.2f; share with sum above 4 sigma %.3f" % (len(F), F.Nl.sum(), F.Bl.sum(), F.Nt.sum(), F.Bt.sum(), (F.Nl - F.Bl).mean(), (F.Nl - F.Bl).std() / len(F)**.5, (F.Nt - F.Bt).mean(), (F.Nt - F.Bt).std() / len(F)**.5, (F.sg > 4).mean()))
        r = load("real"); u = r[r.okc & (r.sg > 4)]; print("real: clusters", len(r), "passing the model cut", r.okc.sum(), "sum above 4 sigma", len(u), "stars", int(u.S.sum()), "field", int((u.Bl + u.Bt).sum())); rng = np.random.default_rng(0); E = []
        for _ in range(8): v = u.copy(); fr = 1 / (1 + np.exp(-rng.normal(0, .15, len(v)))); S = v.S / (.5 * (v.compl + v.compt)); v["Nl"] = rng.poisson(v.Bl + v.compl * S * fr); v["Nt"] = rng.poisson(v.Bt + v.compt * S * (1 - fr)); E.append(fit(like(v))[:2])
        print("forecast of the error of the mean ln q with own scatter 0.15: %.3f" % np.mean([e for _, e in E])); print(u.sort_values("S", ascending=False)[["name", "dist", "age", "mass", "S", "sg"]].head(25).round(1).to_string(index=False))
    if sys.argv[1] == "open":
        r = load("real"); u = r[r.okc & (r.sg > 4)].copy(); show("ALL", u); f = lambda l, w: show(l, u[w]) if w.sum() > 4 else None
        for l, w in (("nearer than 400 pc", u.dist < 400), ("400 to 650 pc", u.dist >= 400), ("younger than 250 Myr", u.age < 8.4), ("older than 250 Myr", u.age >= 8.4), ("mass below 200", u.mass < 200), ("mass above 200", u.mass >= 200)): f(l, w)
        u["ql"] = u.Nl - u.Bl; u["qt"] = u.Nt - u.Bt; u["q"] = (u.ql / u.compl) / (u.qt / u.compt); print(u.sort_values("S", ascending=False)[["name", "dist", "age", "mass", "Nl", "Bl", "Nt", "Bt", "compl", "compt", "q"]].round(2).to_string(index=False)); u.to_parquet(R + "opened.parquet")
    if sys.argv[1] == "var":
        rng = np.random.default_rng(0)
        for t in ["", "_mask", "_narrow", "_wide", "_shift7", "_bovy", "_heavy"]:
            if not glob.glob(R + "out_real%s_[0-9].jsonl" % t): continue
            r = load("real" + t); u = r[r.okc & (r.sg > 4)]; show("variant %s" % (t or "main"), u); a = (u.Nl - u.Bl + 1).clip(.5) / u.compl; b = (u.Nt - u.Bt + 1).clip(.5) / u.compt; y = np.log(a / b).values; md = [np.median(rng.choice(y, len(y))) for _ in range(4000)]; e = (a - b) / (a + b); print("      median ln q %+.3f +- %.3f | mean eps %+.3f +- %.3f | leading richer in %d of %d | all stars together: q %.3f" % (np.median(y), np.std(md), e.mean(), e.std() / len(e)**.5, (y > 0).sum(), len(y), a.sum() / b.sum()))
            z = r[r.name.isin(["Melotte_25", "Melotte_111", "NGC_2632", "COIN-Gaia_13", "NGC_752", "CWNU_1084"])]
            print("      " + "; ".join("%s %d-%.0f : %d-%.0f, q %.2f" % (n, c, d, f, g, max(c - d, .5) / h / (max(f - g, .5) / k)) for n, c, d, f, g, h, k in zip(z["name"], z.Nl, z.Bl, z.Nt, z.Bt, z.compl, z.compt)), flush=True)
