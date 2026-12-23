"""Do injected shifts come back with the right size? Published events with a known theta_E are put into the raw CCD epochs and the G photometry of a neighbour star (same field, same brightness), then binned, merged and fitted by exactly the code that made data/lensing/long/fit.parquet.
inj.py list                      choose events (forecast chance of a precise theta_E above 0.05, G < 18.5) and one neighbour each -> long/inj_list.csv
inj.py run k n                   part k of n -> long/inj_k.csv   (true light-curve parameters: DR4 level 1 source share, published tE, u0, |piE|, random direction; theta_E = median of the forecast)
inj.py one source_id t0 tE_yr u0 piE thE fs n   the same event put into n neighbours of one star -> long/inj_<source_id>.csv
Columns: lin = theta_E with the light-curve shape fixed at the truth; n = no blend; v = free offset blend; e_* errors, dL_* gains."""
import os, sys, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
import pubpie as P, ofit, ephem, mlsv; from gdr4 import tap, epochs; D = P.D; G = np.array([0., .1, .2, .3, .5, .8])
def near(sid, ra, de, gm, n, dg=.3):
    for r in (.04, .1, .25, .6):
        q = tap.tap(f"SELECT source_id,phot_g_mean_mag AS gm,ruwe,phot_variable_flag AS pv,DISTANCE(POINT({ra},{de}),POINT(ra,dec)) AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra},{de},{r})) AND phot_g_mean_mag BETWEEN {gm - dg} AND {gm + dg} AND source_id<>{sid}"); q = q[(q.pv != "VARIABLE") & ~(q.ruwe > 1.4)].sort_values("sep")   # quiet stars: a companion of the neighbour would add its own shift
        if len(q) >= n + 2: break
    return q.head(n + 2)
def inject(nb, q, thE, f0):
    """neighbour nb with the event q (barycentric, order of ofit) added: arguments of mlsv."""
    x = epochs.fetch([nb])[nb]; c = epochs.ccds(x); ra, de = x.ra0.iloc[0], x.dec0.iloc[0]; f = lambda t: ephem.factors(t * ephem.YR + ephem.TREF, ra, de); pE, pN = f(c.t.values); c["w"] = c.w + thE * ofit.cols(q, (c.t.values, np.sin(c.th.values), np.cos(c.th.values), pE, pN), f0, 1.)[0]
    b = epochs.bin_transits(c); b["s"] = b.s / np.sqrt(np.maximum(b.chi, 1.)); v = [b[k].values.astype(float) for k in ("t", "th", "w", "s", "chi", "fw")] + list(f(b.t.values)); import oall; p = oall.gphot(nb); p = p[~p.tid.isin(set(x.transit_id[x.multipeak.astype(str).str.lower().eq('true') | x.blended.astype(str).str.lower().eq('true')]))]; p = p[np.isfinite(p.m) & np.isfinite(p.e) & (p.e > 0) & (p.e < .3)]; t = p.t.values.astype(float); A = np.empty(len(t)); ofit.amp(q, t, *f(t), A)
    return v, (t, p.m.values.astype(float) - 2.5 * np.log10(f0 * A + 1 - f0), p.e.values.astype(float)), (np.empty(0),) * 3, ra, de
def lin(A, q, f0):
    v = ofit.visits(A[0], 0.); t, th, y, e, _, fw, pE, pN = v; S, C = np.sin(th), np.cos(th); o = None
    for sv in G:
        W = 1 / np.hypot(e, sv); X = np.column_stack([S, C, fw, t * S, t * C, ofit.cols(q, (t, S, C, pE, pN), f0, 1.)[0]]) * W[:, None]; b, *_ = np.linalg.lstsq(X, y * W, rcond=None); L = ((y * W - X @ b) ** 2).sum() - 2 * np.log(W).sum()
        if o is None or L < o[0]: o = (L, b[-1], np.linalg.inv(X.T @ X)[-1, -1] ** .5)
    return o[1:]
def one(nb, q, thE, f0):
    A = inject(nb, q, thE, f0); S = ofit.starts(q[0], np.exp(q[1]), abs(q[2])); m = mlsv.masks(A, S); r = dict(zip(("lin", "e_lin"), lin(A, q, f0)))
    for n, mode in (("n", 1.), ("v", 0.)): a, b = mlsv.prof(A, S, mode, 1, G, m), mlsv.prof(A, S, mode, 0, G, m); r.update({"dL_" + n: b[0] - a[0], "th_" + n: a[2]["thE"], "e_" + n: a[2]["ethE"], "pi_" + n: a[2]["piE"], "fs_" + n: a[2]["gs"]})
    return r
def ready(ids):
    import phot; print("photometry missing:", len(phot.fetch(ids, 1)), flush=True)
    for k in range(0, len(ids), 25): epochs.fetch(ids[k:k + 25], "EPOCH_ASTROMETRY", chunk=25)
def loop(T, f):
    O = []
    for r in T.itertuples():
        q = np.array([r.t0, np.log(r.tE), r.u0, r.phi, np.log(r.piE)])
        try: O.append(dict(r._asdict(), **one(int(r.nb), q, r.thE, r.fs)))
        except Exception as e: print(r.nb, repr(e)[:150], flush=True); continue
        if len(O) % 5 == 0: pd.DataFrame(O).to_csv(f, index=False); print(len(O), "of", len(T), flush=True)
    pd.DataFrame(O).to_csv(f, index=False); return pd.DataFrame(O)
if __name__ == "__main__":
    g = np.random.default_rng(11); a = sys.argv
    if a[1] == "list":
        d = pd.read_parquet(D + "/why.parquet"); d = d[(d.P20 > .05) & (d.gm < 18.5) & d.t0.between(2014.5, 2020.5)]; O = []
        for r in d.itertuples():
            try: n = near(r.source_id, r.ra, r.dec, r.gm, 1)
            except Exception as e: print(r.source_id, repr(e)[:100], flush=True); continue
            if len(n): O.append(dict(source_id=r.source_id, nb=int(n.source_id.iloc[0]), gm=r.gm, sig=r.sig, t0=r.t0 - 2017.5, tE=r.tE / 365.25, u0=(r.u0 if r.u0 == r.u0 else .4) * g.choice([-1, 1]), phi=g.uniform(0, 6.283), piE=float(np.clip(r.piE, .005, 1.)), thE=r.th50 if r.th50 == r.th50 else .8, fs=float(np.clip(r.fs, .05, 1.)) if r.fs == r.fs else 1.))
        o = pd.DataFrame(O); o.to_csv(D + "/../inj_list.csv", index=False); print(len(o), "events with a neighbour"); ready([int(i) for i in o.nb])
    if a[1] == "ready": ready([int(i) for i in pd.read_csv(D + "/../inj_list.csv").nb])
    if a[1] == "run": k, n = int(a[2]), int(a[3]); loop(pd.read_csv(D + "/../inj_list.csv").iloc[k::n], f"{D}/../inj_{k}.csv")
    if a[1] == "one":
        s = int(a[2]); t0, tE, u0, pi, th, fs = map(float, a[3:9]); n = int(a[9]); z = tap.tap(f"SELECT ra,dec,phot_g_mean_mag AS gm FROM gaiadr4.gaia_source WHERE source_id={s}").iloc[0]; q = near(s, z.ra, z.dec, z.gm, n, .4).head(n); ids = [int(i) for i in q.source_id]; ready(ids)
        T = pd.DataFrame(dict(source_id=s, nb=ids, gm=z.gm, sig=np.nan, t0=t0, tE=tE, u0=u0 * g.choice([-1, 1], len(ids)), phi=g.uniform(0, 6.283, len(ids)), piE=pi, thE=th, fs=fs)); o = loop(T, f"{D}/../inj_{s}.csv")
        for c in ("lin", "th_n", "th_v"): e = o["e_" + c.replace("th_", "")]; print("%-5s injected %.2f, back %.2f (%.2f to %.2f), mean %.3f +- %.3f, ratio %.2f; pull scatter %.2f" % (c, th, *o[c].quantile([.5, .16, .84]), o[c].mean(), o[c].std() / len(o) ** .5, o[c].median() / th, ((o[c] - th) / e).std()))
