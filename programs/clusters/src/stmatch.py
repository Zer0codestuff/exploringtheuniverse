"""Streams, step 2: distance of each stream (globular cluster sequences against colour-magnitude diagram, combined with parallaxes), match to the all-sky store, halo field controls from the store for the unevolved stars.
-> data/clusters/st/stars.parquet (role 1 stream, 0 control)"""
import sys, numpy as np, pandas as pd, healpy as hp, pyarrow.parquet as pq
sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import stsel as A, dmprof as M; from concurrent.futures import ProcessPoolExecutor
pr = pd.read_parquet("data/clusters/props.parquet", columns=["cluster", "ebv", "feh"]).groupby("cluster").first(); FD = {"NGC_4590": -2.23, "NGC_6397": -2.0, "NGC_6752": -1.54, "NGC_5904": -1.29, "NGC_104": -.72}
def fid():
    O = {}
    for n, z in FD.items():
        d, q = M.load(n, 19.); d = d[np.hypot(d.vr, d.vt) < 4 * np.hypot(q.sig0, d.er)]; e = pr.ebv[n]; m = d.phot_g_mean_mag - 5 * np.log10(q.D * 100) - 2.74 * e; c = d.bp_rp - 1.339 * e; g = np.arange(-2.5, 6.5, .15); y = np.array([c[(m - x).abs() < .15].median() if ((m - x).abs() < .15).sum() > 5 else np.nan for x in g]); O[z] = (g, pd.Series(y).interpolate().values)
    return O
def dist(s, feh, F):
    z = min(F, key=lambda k: abs(k - feh)); g, y = F[z]; ok = np.isfinite(y); g, y = g[ok], y[ok]; D = np.geomspace(.3, 45, 400); L = []
    e = np.hypot(.05, .02 * 10 ** (.25 * np.clip(s.G0 - 17.5, 0, 4)))
    for x in D: m = s.G0.values - 5 * np.log10(x * 100); r = (s.c0.values - np.interp(m, g, y, left=9, right=9)) / e; L.append(np.log(.03 + np.exp(-.5 * np.clip(r, -30, 30) ** 2)).sum())
    ep = np.interp(s.G0, [13, 15, 17, 18, 19, 20, 21], [.02, .03, .07, .12, .22, .45, 1.]); L = np.array(L); r = (s.plx.values[:, None] + .035 - 1 / D[None]) / ep.values[:, None] if hasattr(ep, "values") else (s.plx.values[:, None] + .035 - 1 / D[None]) / np.asarray(ep)[:, None]
    P = np.log(.03 + np.exp(-.5 * np.clip(r, -30, 30) ** 2)).sum(0); T = L + P; return D[T.argmax()], D[L.argmax()], D[P.argmax()], z
def store(a):
    n, want = a; s = pq.read_table(f"data/allsky/src/{n}.parquet", columns=["source_id", "ra0", "dec0", "g", "nueff"]).to_pandas(); t = pq.read_table(f"data/allsky/stat/{n}.parquet", columns=["nt", "plx", "eplx", "pmra", "pmdec", "c5"]).to_pandas(); s = pd.concat([s, t], axis=1); s["row"] = np.arange(len(s)); s["file"] = n; O = []
    if len(want):
        u = hp.ang2vec(s.ra0.values, s.dec0.values, lonlat=True); v = hp.ang2vec(want.ra.values, want.dec.values, lonlat=True)
        for w, x in zip(want.itertuples(), v):
            k = np.degrees(np.sqrt(((u - x) ** 2).sum(1))) * 3600; j = np.flatnonzero((k < 1.0) & (np.hypot(s.pmra - w.pmra, s.pmdec - w.pmdec) < 5).values)
            if len(j): j = j[k[j].argmin()]; O.append(dict(s.iloc[j]) | dict(dr3=w.dr3, role=1, sep=k[j]))
    vt = 4.74047 * np.hypot(s.pmra, s.pmdec) / (s.plx + .035).clip(lower=.05); c = s[(vt > 220) & (vt < 600) & (s.plx > .35) & (s.plx / s.eplx > 12) & (s.nt >= 40) & (s.g > 12)]; c = c.assign(role=0, dr3=0, sep=0.); return pd.concat([pd.DataFrame(O), c])
if __name__ == "__main__":
    d = A.atlas(); t = A.table(); F = fid(); R = []
    for k, s in d.groupby("sid"): f = float(t.feh[t.sid == k].iloc[0]); R.append((k, *dist(s, f, F)))
    R = pd.DataFrame(R, columns="sid D Dcmd Dplx fid".split()); t = t.merge(R, on="sid"); t.to_csv("data/clusters/st/streams.csv", index=False); n = d[d.G0 < 16].groupby("sid").size(); t["n16"] = t.sid.map(n); print(t[t.n16 > 5][["sid", "name", "feh", "n16", "D", "Dcmd", "Dplx"]].round(2).to_string(), flush=True)
    b = d[d.G0 < 16].copy(); b["key"] = np.left_shift(hp.ang2pix(4096, b.ra.values, b.dec.values, lonlat=True, nest=True).astype(np.int64), 35); X = pd.read_parquet("data/clusters/oc/storeidx.parquet"); X = X.sort_values("lo"); lo, hi, nm = X.lo.values, X.hi.values, X.name.values; G = {}
    for i, k in enumerate(b.key):
        for j in np.flatnonzero((lo <= k + (1 << 35)) & (hi >= k)): G.setdefault(nm[j], []).append(i)
    r = np.random.default_rng(4); J = [(x, b.iloc[G.get(x, [])]) for x in nm]; J = [j for j in J if len(j[1]) or r.uniform() < .35]; print("files", len(J), "of", len(nm), flush=True)
    with ProcessPoolExecutor(2) as ex: O = pd.concat(ex.map(store, J, chunksize=16)); O["source_id"] = O.source_id.astype(np.int64)
    O = O.merge(b[["dr3", "sid", "G0", "c0", "rv", "erv"]], on="dr3", how="left"); O.to_parquet("data/clusters/st/stars.parquet"); print("stream stars found", (O.role == 1).sum(), "of", len(b), "unique", O[O.role == 1].dr3.nunique(), "halo controls", (O.role == 0).sum())
