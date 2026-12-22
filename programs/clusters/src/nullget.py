"""Stars without proper motion in gaia_source (acceleration and poorly constrained orbit solutions) in the sky files of the globular cluster and field samples, with their single-star solution from AllSourceAstrometry.
-> data/clusters/null_gs.parquet, null_asa.parquet"""
import sys, os, time, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); src = open("programs/clusters/src/nbbulk.py").read().split("def rows")[0]; exec(src); import bulk, pyarrow.compute as pc
O1, O2 = "data/clusters/null_gs.parquet", "data/clusters/null_asa.parquet"
C = ["source_id", "ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "bp_rp", "phot_g_n_obs", "phot_bp_n_obs", "radial_velocity", "radial_velocity_error", "rv_nb_transits", "phot_variable_flag", "phot_variable_best_class", "l", "b", "astrometry_origin", "ruwe"]
s = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "mem", "phot_g_mean_mag"]); I = np.sort(s[s.mem & (s.phot_g_mean_mag < 16.05)].source_id.values); F["k"] = [np.searchsorted(I, h, "right") - np.searchsorted(I, l, "left") for l, h in zip(F.lo, F.hi)]
# files that hold a cluster member (as in fieldsel.py), plus every file that touches a cluster cone
P = np.sort(np.unique(np.concatenate([hp.query_disc(4096, hp.ang2vec(r.ra, r.dec, lonlat=True), np.radians(r.ang), inclusive=True, nest=True) for r in c.itertuples()]))) << 35; F["cone"] = [np.searchsorted(P, h, "right") > np.searchsorted(P + (1 << 35) - 1, l, "left") for l, h in zip(F.lo, F.hi)]; Q = F[(F.k > 0) | F.cone]; print(len(Q), "files, with members", (F.k > 0).sum(), flush=True); T0 = time.time(); N = [0]
def go(x):
    for a in range(6):
        try:
            with fs.open(H + x.f, cache_type="readahead") as h:
                p = pq.ParquetFile(h); W = [y for y in C if y in p.schema_arrow.names]; O = []
                for r in range(p.metadata.num_row_groups): d = p.read_row_group(r, W); d = d.filter(pc.and_(pc.less(d["phot_g_mean_mag"], 16.05), pc.is_null(d["pmra"], nan_is_null=True))).to_pandas(); O.append(d)
                N[0] += 1
                if N[0] % 50 == 0: print(N[0], f"{time.time()-T0:.0f}s", flush=True)
                return pd.concat(O).assign(fk=x.k)
        except Exception as e: err = e; time.sleep(3 * 2 ** a)
    print("ERR", x.f, str(err)[:200], flush=True)
if __name__ == "__main__":
    if not os.path.exists(O1):
        with ThreadPoolExecutor(6) as ex: d = pd.concat([y for y in ex.map(go, list(Q.itertuples())) if y is not None])
        d.to_parquet(O1)
    d = pd.read_parquet(O1); print("null stars G < 16.05:", len(d), d.astrometry_origin.value_counts().to_dict() if "astrometry_origin" in d else "")
    bulk.get("All-source/AllSourceAstrometry", d.source_id.values, ["source_id", "in_gaia_source", "astro_pipeline", "ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "pmra_pmdec_corr", "ruwe", "astrometric_params", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "blended"]).to_parquet(O2); print("DONE")
