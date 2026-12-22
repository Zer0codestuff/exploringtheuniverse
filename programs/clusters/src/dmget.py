"""Goal 2 of round 3: DR4 stars around globular clusters out to 1.3 Jacobi radii (field ring included), G < 19, wide proper motion window -> data/clusters/dm/<cluster>.parquet"""
import sys, os, time, numpy as np, pandas as pd
sys.path[:0] = [".", "programs/clusters/src"]; import gctab as gt, healpy as hp; from concurrent.futures import ThreadPoolExecutor; exec(open("programs/clusters/src/nbbulk.py").read().split("def rows")[0])
import pyarrow.parquet as pq
C = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe,astrometric_excess_noise,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used,radial_velocity,radial_velocity_error".split(",")
def rows(x, P, ok):
    for a in range(6):
        try:
            with fs.open(H + x, cache_type="readahead") as h:
                p = pq.ParquetFile(h); j = p.schema_arrow.names.index("source_id"); O = []
                for r in range(p.metadata.num_row_groups):
                    s = p.metadata.row_group(r).column(j).statistics; lo, hi = s.min >> 35, s.max >> 35
                    if np.searchsorted(P, hi, "right") > np.searchsorted(P, lo, "left"): d = p.read_row_group(r, C).to_pandas(); d = d[np.isin(d.source_id.values >> 35, P)]; O.append(ok(d))
                return pd.concat(O) if O else None
        except Exception as e: err = str(e)[:100]; time.sleep(3 * 2 ** a)
    raise IOError(x + err)
L = "NGC_3201 NGC_104 NGC_5139 NGC_5272 NGC_6752 NGC_6397 NGC_5904 NGC_4590 NGC_1851 NGC_6809 NGC_288 NGC_7078 NGC_4372 NGC_6205 NGC_6341 NGC_362 NGC_6121 NGC_6218 NGC_6254 NGC_5024 NGC_7089 NGC_7099 NGC_6362 NGC_2808".split()
t = pd.read_parquet("data/clusters/gcorb.parquet").set_index("name")
for n in L:
    f = f"data/clusters/dm/{n}.parquet"
    if os.path.exists(f): continue
    q = t.loc[n]; rad = min(1.35 * q.ang, 2.6); s0 = q.sig0 / 4.74 / q.D; w = max(3.5 * s0, 1.2); t0 = time.time()
    ok = lambda d: d[(d.phot_g_mean_mag < 19) & ((d.pmra - q.pmra).abs() < w) & ((d.pmdec - q.pmdec).abs() < w) & (d.parallax < 1 / q.D + .35)]
    P = np.sort(hp.query_disc(4096, hp.ang2vec(q.ra, q.dec, lonlat=True), np.radians(rad), inclusive=True, nest=True)).astype(np.int64); X = [x.f for x in F.itertuples() if np.searchsorted(P << 35, x.hi, "right") > np.searchsorted(((P + 1) << 35) - 1, x.lo, "left")]
    with ThreadPoolExecutor(6) as ex: d = pd.concat([y for y in ex.map(lambda x: rows(x, P, ok), X) if y is not None]).drop_duplicates("source_id")
    d.to_parquet(f); print(n, f"rad {rad:.2f} window {w:.2f}", len(d), f"{time.time()-t0:.0f}s", flush=True)
