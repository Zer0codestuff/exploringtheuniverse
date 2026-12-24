"""Schema and column sizes of the bulk GaiaSourceWithRv and all-source astrometry tables"""
import sys, io, struct; sys.path.insert(0, 'nodes/star-stream-gd1-calm-sideways'); import bulk, pyarrow.parquet as pq
W = 'source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error ruwe phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag phot_bp_rp_excess_factor radial_velocity radial_velocity_error grvs_mag rv_nb_transits non_single_star'.split()
for p in sys.argv[1:]:
    L = bulk.files(p); print(p, len(L), sum(n for _, n in L) / 1e9, L[:1]); f, n = L[len(L) // 2]; b = bulk.rng(bulk.HOST + f, n - 8, n); l = struct.unpack('<I', b[:4])[0] + 8; m = pq.read_metadata(io.BytesIO(bulk.rng(bulk.HOST + f, n - l, n))); print(m); S = {}
    for i in range(m.num_row_groups):
        for j in range(m.num_columns): c = m.row_group(i).column(j); S[c.path_in_schema] = S.get(c.path_in_schema, 0) + c.total_compressed_size
    T = sum(S.values()); print({k: round(S.get(k, 0) / m.num_rows, 2) for k in W}, 'sum share', sum(S.get(k, 0) for k in W) / T); print(list(S))
