"""Control sample: halo field giants (tangential speed > 200 km/s) from the same sky files as the clusters, same G, absolute magnitude and colour range.
-> data/clusters/field.parquet (columns like stars.parquet: D from parallax, cluster = 'FIELD')"""
import sys, time, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); src = open("programs/clusters/src/nbbulk.py").read().split("def rows")[0]; exec(src)
import pyarrow.compute as pc
C = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "radial_velocity", "radial_velocity_error", "phot_variable_flag", "l", "b"]
X = set(); s = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "mem", "phot_g_mean_mag", "cluster"]); I = np.sort(s[s.mem & (s.phot_g_mean_mag < 16.05)].source_id.values); M = np.sort(s.source_id.values)
F["k"] = [np.searchsorted(I, h, "right") - np.searchsorted(I, l, "left") for l, h in zip(F.lo, F.hi)]; Q = F[F.k > 0].sort_values("k", ascending=False); print(len(Q), "files", flush=True)
cl = gt.load(); cx = hp.ang2vec(cl.ra.values, cl.dec.values, lonlat=True)
def go(x):
    for a in range(6):
        try:
            with fs.open(H + x, cache_type="readahead") as h:
                p = pq.ParquetFile(h); O = []
                for r in range(p.metadata.num_row_groups):
                    d = p.read_row_group(r, C); d = d.filter(pc.and_(pc.and_(pc.less(d["phot_g_mean_mag"], 16.0), pc.greater(d["phot_g_mean_mag"], 11.0)), pc.and_(pc.greater(d["parallax"], .03), pc.less(d["parallax"], .55)))).to_pandas()
                    d["D"] = 1 / (d.parallax + .035); d["vt"] = 4.7405 * d.D * np.hypot(d.pmra, d.pmdec); MG = d.phot_g_mean_mag - 5 * np.log10(d.D * 100)
                    d = d[(d.vt > 200) & (d.parallax / d.parallax_error > 7) & (d.parallax_error < .04) & (MG < 2.5) & (MG > -3) & (d.bp_rp > .8) & (d.bp_rp < 2) & (d.b.abs() > 10)]; O.append(d)
                return pd.concat(O)
        except Exception as e: err = e; time.sleep(3 * 2 ** a)
    print("ERR", x, err, flush=True)
if __name__ == "__main__":
    t = time.time()
    with ThreadPoolExecutor(6) as ex: d = pd.concat([y for y in ex.map(go, Q.f) if y is not None])
    r = np.degrees(np.arccos(np.clip((hp.ang2vec(d.ra.values, d.dec.values, lonlat=True) @ cx.T).max(1), -1, 1))); d = d[(r > 1) & ~d.source_id.isin(M)].drop_duplicates("source_id"); d["cluster"] = "FIELD"; d.to_parquet("data/clusters/field.parquet"); print(len(d), f"{time.time()-t:.0f}s"); print(d[["D", "phot_g_mean_mag", "bp_rp", "vt", "ruwe"]].describe().round(2).to_string())
    d[["source_id", "D", "cluster"]].to_parquet("data/clusters/ep/list_field.parquet")
