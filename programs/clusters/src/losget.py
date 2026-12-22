"""Round 4 goal A: Gaia DR4 stars with velocities around a cluster (bulk files, no quality cut) -> data/clusters/ocen/gs_<name>.parquet"""
import sys, re, time, requests, numpy as np, pandas as pd, healpy as hp, fsspec, pyarrow.parquet as pq
sys.path[:0] = ["programs/clusters/src"]; import dmprof as M; from concurrent.futures import ThreadPoolExecutor
C = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used,radial_velocity,radial_velocity_error,rv_nb_transits,rv_expected_sig_to_noise,rv_renormalised_gof,rv_chisq_pvalue,rv_amplitude_robust,grvs_mag".split(",")
U = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"; fs = fsspec.filesystem("http", block_size=2 ** 20); L = re.findall(r"data/\S+?\.parquet", requests.get(U + "_data_file_sizes.txt", timeout=60).text)
for n in sys.argv[1:]:
    q = M.T.loc[n]; rad = min(1.35 * q.ang, 2.6); P = np.sort(hp.query_disc(4096, hp.ang2vec(q.ra, q.dec, lonlat=True), np.radians(rad), inclusive=True, nest=True)).astype(np.int64); X = []
    for x in L:
        g = re.search(r"region=([0-9a-fA-F]+)", x)[1]; lv = len(g) - 1; pix = int(g[0], 16) * 4 ** lv + (int(g[1:], 4) if lv else 0); lo, hi = pix << (59 - 2 * lv), ((pix + 1) << (59 - 2 * lv)) - 1
        if np.searchsorted(P << 35, hi, "right") > np.searchsorted(((P + 1) << 35) - 1, lo, "left"): X.append(x)
    def rows(x):
        for a in range(7):
            try:
                with fs.open(U + x, cache_type="readahead") as h:
                    p = pq.ParquetFile(h); nm = p.schema_arrow.names; c = [k for k in C if k in nm]; j = nm.index("source_id"); O = []
                    for r in range(p.metadata.num_row_groups):
                        s = p.metadata.row_group(r).column(j).statistics
                        if np.searchsorted(P, s.max >> 35, "right") > np.searchsorted(P, s.min >> 35, "left"): d = p.read_row_group(r, c).to_pandas(); d = d[np.isin(d.source_id.values >> 35, P)]; O.append(d[d.phot_g_mean_mag < 18.5])
                    return pd.concat(O) if O else None
            except Exception as e: err = e; time.sleep(3 * 2 ** a)
        raise IOError(x + str(err))
    with ThreadPoolExecutor(4) as ex: d = pd.concat([y for y in ex.map(rows, X) if y is not None]).drop_duplicates("source_id")
    d.to_parquet(f"data/clusters/ocen/gs_{n}.parquet"); print(n, len(X), "files", len(d), "stars", d.radial_velocity.notna().sum(), "with velocity; missing columns", [c for c in C if c not in d], flush=True)
