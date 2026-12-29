"""Round 11: (1) parallax and motion of double stars from the nss tables, for stars with a speed but no parallax in gaia_source;
(2) completeness of the speeds: 45 random files of GaiaSource, all stars nearer than 500 pc, with or without a speed. No cluster, no tail."""
import sys, os, glob, warnings; sys.path.insert(0, 'nodes/star-stream-gd1-calm-sideways'); warnings.filterwarnings('ignore'); import bulk, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
O = 'data/clusters/r12/'; C = 'source_id solution_type significance ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error'.split()
if not os.path.exists(O + 'nss.parquet'):
    I = np.sort(np.concatenate([(lambda d: d.source_id[d.parallax.isna()].values)(pd.read_parquet(f, columns=['source_id', 'parallax'])) for f in glob.glob(O + 'rv/s*.parquet')])); R = []
    for p in ('Non-single_stars/NssAccelerationAstro/', 'Non-single_stars/NssTwoBodyOrbit/'):
        def get(z): d = bulk.table(*z, C); d = d[d.parallax > 1.6]; v = d.source_id.values.astype('int64'); return d[I[np.minimum(np.searchsorted(I, v), len(I) - 1)] == v]
        with ThreadPoolExecutor(8) as ex: d = pd.concat(list(ex.map(get, bulk.files(p))), ignore_index=True)
        print(p, len(d), d.solution_type.value_counts().to_dict(), flush=True); R.append(d)
    d = pd.concat(R, ignore_index=True); d['alt'] = d.solution_type.str.contains('Alternative'); d = d.sort_values(['source_id', 'alt', 'significance'], ascending=[True, True, False]).drop_duplicates('source_id').drop(columns='alt'); d.to_parquet(O + 'nss.parquet'); print('stars without parallax', len(I), 'nearer than 625 pc in the nss tables', len(d), flush=True)
if not os.path.exists(O + 'comp.parquet'):
    L = [z for z in bulk.files('GaiaSource/') if 'region' in z[0]]; J = np.random.default_rng(4).choice(len(L), 45, replace=False); C = 'source_id parallax parallax_error phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag radial_velocity radial_velocity_error l b'.split(); R = []
    for j in J: d = bulk.table(*L[j], C); R.append(d[((d.parallax > 2) | d.parallax.isna()) & (d.phot_g_mean_mag < 17.5)].assign(file=j))
    d = pd.concat(R, ignore_index=True); d.to_parquet(O + 'comp.parquet')
d = pd.read_parquet(O + 'comp.parquet'); d['bin'] = np.floor(d.phot_g_mean_mag * 2) / 2; d['rv'] = d.radial_velocity.notna(); d['good'] = d.radial_velocity_error < 5; d['nopar'] = d.parallax.isna(); q = d[~d.nopar]; print(q[q.bin >= 5].groupby('bin').agg(n=('rv', 'size'), rv=('rv', 'mean'), good=('good', 'mean')).round(3).to_string()); g = q[q.bin.between(12, 14)].groupby('file').agg(n=('rv', 'size'), rv=('rv', 'mean'), good=('good', 'mean')); print('from file to file, G 12 to 14.5:', g[g.n > 200].describe().round(3).to_string())
