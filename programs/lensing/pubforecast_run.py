"""Forecast part of pubforecast.py. Reads scan times, scan angles, errors and G of the epochs (not the measured positions), the published tE and piE, and the frozen Galactic model."""
import os, sys, numpy as np, pandas as pd
import pubpie as P; from gdr4 import epochs, fit; D = P.D; K = 8.144
def visits(b):
    b = b.sort_values("t").astype(float); v = np.r_[0, np.cumsum((np.diff(b.t) > .004) | (np.abs(np.diff(np.unwrap(b.th.values))) > .07))]; W = 1 / (b.s.values ** 2 * np.maximum(b.chi.values, 1.) + .035 ** 2); n = np.bincount(v, W); g = lambda x: np.bincount(v, W * x) / n; th = np.arctan2(g(np.sin(b.th.values)), g(np.cos(b.th.values))); return g(b.t.values), th, g(b.fw.values), np.sqrt(1 / n + .06 ** 2)
def err(sid, ra, de, t0, tE, u0, piE):
    f = f"{epochs.CACHE}/EPOCH_ASTROMETRY/{sid}.parquet"
    if not os.path.exists(f): return np.nan, 0
    b = epochs.load(sid)
    if len(b) < 12: return np.nan, 0
    t, th, fw, e = visits(b); E, N = fit.parallax_factors(t, ra, de); S, C = np.sin(th), np.cos(th); o = []
    for sg in (1, -1):
        for phi in np.arange(0, 6.2, .785):
            x, y = fit.lens_u(t, E, N, t0, tE, sg * u0, phi, piE); X = np.column_stack([S, C, fw, t * S, t * C, (S * x + C * y) / (x * x + y * y + 2)]) / e[:, None]; o.append(np.linalg.pinv(X.T @ X)[-1, -1] ** .5)
    return float(np.median(o)), len(t)
def run():
    B = pd.read_csv(D + "/best.csv"); Q = pd.read_csv(D + "/published_piE.csv"); C = pd.read_parquet(D + "/chains.parquet"); g = np.random.default_rng(8); L = pd.read_parquet(D + "/list.parquet").set_index("source_id"); M = pd.read_parquet("data/lensing/galmodel_1.parquet"); M = M[(M.w > 0) & (M.tE > .05) & (M.tE < 10)]; lt, lp = np.log10(M.tE.values * 365.25), np.log10(M.piE.values); w = M.w.values; m, th = M.M.values, M.thE.values; far = M.DS.values > 3000; O = []
    for r in B.itertuples():
        q = Q[(Q.source_id == r.source_id) & (Q.ref == r.ref)]; use = "chain" if r.ref == "Golovich 2022" else "gauss"
        if use == "chain": s = C[C.name.isin(q.name)].piE.values; s = g.choice(s, 200); ws = np.ones(200)
        else:
            q = q[(q.pN_e > 0) & (q.pE_e > 0) & np.isfinite(q.pN_e + q.pE_e)]; q = q[q.chi2.isna() | (q.chi2 < q.chi2.min() + 50)]
            if not len(q): use, s, ws = "none", None, None
            else: s = np.concatenate([np.hypot(g.normal(a, b, 100), g.normal(c, d, 100)) for a, b, c, d in zip(q.pN, q.pN_e, q.pE, q.pE_e)]); ws = np.maximum(s, .005) ** -2
        u0 = r.u0 if np.isfinite(r.u0) else .4; sg, nv = err(r.source_id, r.ra, r.dec, r.t0 - 2017.5, r.tE / 365.25, u0, min(np.median(s), 1.) if s is not None else .1) if np.isfinite(r.t0) else (np.nan, 0)
        k = w * np.exp(-.5 * ((lt - np.log10(r.tE)) / .1) ** 2) * (far if r.gm > 15.5 and P.near([r.ra], [r.dec], [266.4], [-28.9])[0][0] < 15 * 3600 else 1)
        if s is not None: ls = np.log10(np.maximum(s, 1e-3)); H = np.zeros(len(lp)); 
        if s is not None:
            for x, y in zip(ls, ws / ws.sum()): H += y * np.exp(-.5 * ((lp - x) / .1) ** 2)
            k = k * H
        j = k.sum(); neff = j ** 2 / (k ** 2).sum() if j > 0 else 0
        if neff < 3: O.append(dict(source_id=r.source_id, piE_use=use, sig=sg, nv=nv, neff=neff)); continue
        k = k / j; o = np.argsort(th); cq = np.interp([.16, .5, .84], np.cumsum(k[o]), th[o]); ep = 0 if s is None else np.quantile(s, [.16, .84]) @ [-.5, .5] / np.median(s); fr = np.hypot(sg / th, ep)
        O.append(dict(source_id=r.source_id, piE_use=use, sig=sg, nv=nv, neff=neff, th16=cq[0], th50=cq[1], th84=cq[2], P20=(k * (th / sg > 5)).sum() if sg == sg else np.nan, P23=(k * (m > 2.3)).sum(), P23_20=(k * (m > 2.3) * (th / sg > 5)).sum() if sg == sg else np.nan, Pcl=(k * (m * (1 - 2 * fr) > 2.3)).sum() if sg == sg and s is not None else np.nan, P5=(k * (m > 5)).sum()))
    d = B.merge(pd.DataFrame(O), on="source_id"); d.to_csv(D + "/forecast.csv", index=False); report(d)
def report(d):
    print(len(d), "events; with epochs", (d.nv > 0).sum(), "; piE from", d.piE_use.value_counts().to_dict(), "; no model match", d.th50.isna().sum())
    for lab, x in (("all", d), ("G < 16", d[d.gm < 16]), ("G 16-17", d[d.gm.between(16, 17)]), ("G 17-18", d[d.gm.between(17, 18)]), ("G > 18", d[d.gm > 18]), ("piE < 0.1, peak 2015-2020", d[(d.piE < .1) & d.t0.between(2015, 2020) & (d.piE_use != "none")])):
        print(f"{lab:28s} n {len(x):3d}  median sigma(thE) {x.sig.median():.2f} mas  expected thE better than 20%: {x.P20.sum():.1f}  M > 2.3: {x.P23.sum():.1f}  both: {x.P23_20.sum():.1f}  mass above 2.3 at 2 sigma: {x.Pcl.sum():.2f}  M > 5: {x.P5.sum():.1f}")
