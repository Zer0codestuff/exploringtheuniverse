"""Goal C step 2: clean new N-rich sample and matched normal controls, found in the all-sky store -> data/clusters/dr19/stars.parquet (no companion statistic read)"""
import sys, numpy as np, pandas as pd, healpy as hp, pyarrow.parquet as pq; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; from concurrent.futures import ProcessPoolExecutor
w = pd.read_parquet("data/clusters/dr19/field.parquet"); w = w[w.new & (w.n_h_flags == 0) & (w.c_h_flags == 0) & (w.plx / w.e_plx > 5)]; w = w[w.rich | w.norm]; print("flags clean: rich", w.rich.sum(), "with Ce", (w.rich & (w.ce_h_flags == 0)).sum(), "normal", w.norm.sum())
r = w[w.rich]; n = w[w.norm]; kk = lambda x: np.digitize(x.g_mag, [11.5, 12.5, 13.5, 14.5]) * 1000 + np.digitize(x.plx, [.15, .22, .3, .45, .7]) * 10 + np.digitize(x.fe_h, [-1.3, -1.0]); S = [r]
for k, v in pd.Series(kk(r)).value_counts().items(): q = n[kk(n) == k]; S.append(q.sample(min(len(q), 9 * v), random_state=1))
b = pd.concat(S).reset_index(drop=True); X = pd.read_parquet("data/clusters/oc/storeidx.parquet").sort_values("lo"); lo, hi, nm = X.lo.values, X.hi.values, X.name.values
b["key"] = np.left_shift(hp.ang2pix(4096, b.ra.values, b.dec.values, lonlat=True, nest=True).astype(np.int64), 35); G = {}
for i, k in enumerate(b.key):
    for j in np.flatnonzero((lo <= k + (1 << 35)) & (hi >= k)): G.setdefault(nm[j], []).append(i)
def look(a):
    f, want = a; s = pq.read_table(f"data/allsky/src/{f}.parquet", columns=["source_id", "ra0", "dec0", "g", "nueff"]).to_pandas(); t = pq.read_table(f"data/allsky/stat/{f}.parquet", columns=["nt", "plx", "eplx", "pmra", "pmdec"]).to_pandas(); s = pd.concat([s, t], axis=1); s["row"] = np.arange(len(s)); s["file"] = f; u = hp.ang2vec(s.ra0.values, s.dec0.values, lonlat=True); O = []
    for x in want.itertuples():
        k = np.degrees(np.sqrt(((u - hp.ang2vec(x.ra, x.dec, lonlat=True)) ** 2).sum(1))) * 3600; j = k.argmin()
        if k[j] < 1.5 and abs(s.g[j] - x.g_mag) < .5: O.append(dict(s.iloc[j]) | dict(dr3=x.gaia_dr3_source_id, sep=k[j]))
    return pd.DataFrame(O)
if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex: O = pd.concat(ex.map(look, [(f, b.iloc[i]) for f, i in G.items()], chunksize=8))
    O["source_id"] = O.source_id.astype(np.int64); O = O.merge(b.rename(columns=dict(gaia_dr3_source_id="dr3", plx="plx3"))[["dr3", "rich", "norm", "fe_h", "N", "C", "Al", "Ce", "ce_h_flags", "logg", "snr", "v_rad", "release", "plx3", "g_mag"]], on="dr3").drop_duplicates("source_id"); O["D"] = 1 / (O.plx + .035); q = O[(O.plx / O.eplx > 7) & (O.eplx < .04) & O.D.between(1, 9) & (O.nt >= 40)]; q.to_parquet("data/clusters/dr19/stars.parquet"); print("in the store", len(O), "after quality: rich", q.rich.sum(), "of these Ce measured", (q.rich & (q.ce_h_flags == 0)).sum(), "Ce > 0.3", (q.rich & (q.ce_h_flags == 0) & (q.Ce > .3)).sum(), "Al > 0.1", (q.rich & (q.Al > .1)).sum(), "normal", q.norm.sum())
