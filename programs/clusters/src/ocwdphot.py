"""Goal D: photometric test for a close twin pair as companion, rules in LOG.md (Dec 23). ocwdphot.py null | real"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics"]; import ocwd as O, ocwdfit as F, ocwdrule as R; from tmass import tmass
B = "data/clusters/oc/"; EKG = O.AG - O.RK
nue = lambda c: 1.76 - 1.61 / np.pi * np.arctan(.531 * c)                    # mean wavenumber from BP - RP (Lindegren+ 2021 relation)
def seq(la):
    I = O.I0; lg = np.array(sorted(I.la.unique())); s = I[(I.la == lg[np.abs(lg - la).argmin()]) & I.eep.between(202, 454)].sort_values("m"); return s.m.values, s.G.values, s.K.values, nue((s.BP - s.RP).values)
def triples(MG, la, Amin):
    """all (m1, mi) with total magnitude MG and amplitude above Amin: shift of nueff and G-K against a single star of the same total G"""
    m, G, K, N = seq(la); f = lambda x, y: np.interp(x, m, y); g = np.linspace(.12, m.max(), 250); a, b = np.meshgrid(g, g, indexing="ij"); fa, fb = 10 ** (-.4 * f(a, G)), 2 * 10 ** (-.4 * f(b, G)); tot = -2.5 * np.log10(fa + fb)
    k = (np.abs(tot - MG) < .06) & (b <= a); a, b, fa, fb = a[k], b[k], fa[k], fb[k]; q = fb / fa; A = np.abs(2 * b / (a + 2 * b) - q / (1 + q)) * (a + 2 * b) ** (1 / 3); j = A > Amin
    if not j.any(): return np.zeros((0, 2))
    a, b, fa, fb = a[j], b[j], fa[j], fb[j]; ka, kb = 10 ** (-.4 * f(a, K)), 2 * 10 ** (-.4 * f(b, K)); o = np.argsort(G); t = -2.5 * np.log10(fa + fb)
    return np.c_[(fa * f(a, N) + fb * f(b, N)) / (fa + fb) - np.interp(t, G[o], N[o]), t + 2.5 * np.log10(ka + kb) - np.interp(t, G[o], (G - K)[o])]
def excess(d, mem):
    """d, mem: source_id, ID, g, nueff, k_m. difference to the cluster members within 0.5 mag, with scatter"""
    o = []
    for q in d.itertuples():
        z = mem[(mem.ID == q.ID) & (mem.source_id != q.source_id) & ((mem.g - q.g).abs() < .5)]; r = {"source_id": q.source_id, "nn": len(z)}
        for n, y, v, fl in (("N", z.nueff, q.nueff, .004), ("K", z.g - z.k_m, q.g - q.k_m, .03)):
            j = y.notna(); x = (z.g - q.g)[j]; y = y[j]
            if len(y) < 6 or not np.isfinite(v): r["d" + n], r["s" + n] = np.nan, np.nan; continue
            sl = np.polyfit(x, y, 1)[0] if len(y) > 12 else 0.; u = y - sl * x; r["d" + n] = v - u.median(); r["s" + n] = max(1.4826 * (u - u.median()).abs().median(), fl)
        o.append(r)
    return pd.DataFrame(o)
def test(MG, la, Amin, dN, sN, dK, sK):
    t = triples(MG, la, Amin); s = np.array([sN, sK]); d = np.array([dN, dK]); ok = np.isfinite(d) & np.isfinite(s)
    if not ok.any(): return np.nan, np.nan, len(t), t
    c0 = ((d[ok] / s[ok]) ** 2).sum(); return (np.inf if len(t) == 0 else (((t[:, ok] - d[ok]) / s[ok]) ** 2).sum(1).min()), c0, len(t), t
def twomass(s, f):
    if os.path.exists(f): return pd.read_parquet(f)
    k = tmass(s.rename(columns=dict(ra0="ra", dec0="dec"))[["source_id", "ra", "dec", "pmra", "pmdec"]].reset_index(drop=True)); k.to_parquet(f); return k
if __name__ == "__main__":
    s, st = O.table(); s = s[s.M1.notna() & (s.MGi > np.interp(s.la, *F.TO))].join(st[["det", "T7", "To"]], on="source_id", rsuffix="_"); k = twomass(s, B + "tm_all.parquet"); s["k_m"] = s.source_id.map(k[k.sep < 1.5].drop_duplicates("source_id").set_index("source_id").k_m)
    mem = s[s.det == 0][["source_id", "ID", "g", "nueff", "k_m"]]; r = np.random.default_rng(5)
    if sys.argv[1] == "null":
        z = s[(s.det == 0) & (s.T7 < 12) & (s.To < 20)].sample(1500, random_state=8); x = excess(z, mem).set_index("source_id"); o = []
        for q in z.itertuples():
            e = x.loc[q.source_id]; a1, a2 = F.amax(q.M1, F.lum(O.I0, q.la)); A = r.uniform(a1, a2) if a2 > a1 else a1; c, c0, n, t = test(q.MGi, q.la, A, e.dN, e.sN, e.dK, e.sK); f = {"A": A, "n": n, "c": c, "c0": c0}
            if n: v = t[r.integers(n)]; f["f"], f["f0"], *_ = test(q.MGi, q.la, A, e.dN + v[0], e.sN, e.dK + v[1], e.sK)
            o.append(f)
        o = pd.DataFrame(o); o.to_parquet(B + "phot_null.parquet"); k = o.n > 0; print("stars", len(o), "with an allowed triple", k.sum()); print("quiet members as they are: twin excluded %.3f" % ((o.c > 9) & (o.c0 < 6))[k].mean(), "| with a triple added: wrongly excluded %.4f" % ((o.f > 9) & (o.f0 < 6))[k].mean())
    else:
        import ocwdreal as W; d, _ = W.load(); d = d[d.dark1].copy(); d["k_m"] = d.source_id.map(s.set_index("source_id").k_m); x = excess(d, mem).set_index("source_id"); o = []
        for q in d.itertuples(): e = x.loc[q.source_id]; c, c0, n, _ = test(q.MGi, q.la, q.A - 2 * q.eA, e.dN, e.sN, e.dK, e.sK); o.append(dict(source_id=q.source_id, ntrip=n, ctwin=c, cdark=c0, **e.to_dict()))
        o = pd.DataFrame(o); o["darkphot"] = (o.ctwin > 9) & (o.cdark < 6); o.to_parquet(B + "phot_real.parquet"); print(len(o), o.darkphot.sum())
