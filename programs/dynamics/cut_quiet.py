"""Quiet red dwarfs from one in eight bulk GaiaSource files (chosen at random): all stars with the cuts below -> data/dynamics/cut/md_quiet0.parquet (at most 24,000)."""
import sys, time, concurrent.futures as cf, multiprocessing as mp, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, 'programs/allsky'); import remote
C = ['source_id', 'ra', 'dec', 'b', 'parallax', 'parallax_error', 'pmra', 'pmdec', 'ruwe', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag', 'ipd_frac_multi_peak']
def one(a):
    k, s = a
    for t in range(3):
        try:
            f, p = remote.footer(remote.CDN + k, s, 1 << 19)
            for x, y in remote.spans(p.metadata, set(C), range(p.metadata.num_row_groups), 1 << 16): f.add(x, remote.rng(remote.CDN + k, x, y))
            d = pq.ParquetFile(f).read(columns=C, use_threads=False).to_pandas(); MG = d.phot_g_mean_mag + 5 * np.log10(d.parallax.clip(1e-3)) - 10; return d[(d.parallax > 1.8) & (d.parallax / d.parallax_error > 30) & (d.phot_g_mean_mag < 17.3) & (d.ruwe < 1.15) & (d.ipd_frac_multi_peak < 2) & MG.between(7.5, 12.5)]
        except Exception as e: err = repr(e)[:200]
    print('FAILED', k, err, flush=True)
def batch(L):
    with cf.ThreadPoolExecutor(3) as ex: return [x for x in ex.map(one, L) if x is not None]
if __name__ == '__main__':
    F = pd.read_parquet('data/allsky/files_gs.parquet'); F = F[F.key.str.contains('/data/') & F.key.str.endswith('.parquet')].sample(350, random_state=9); L = list(zip(F.key, F['size'])); t0 = time.time(); R = []
    with mp.get_context('spawn').Pool(3, maxtasksperchild=10) as p:
        for r in p.imap_unordered(batch, [L[j:j + 9] for j in range(0, len(L), 9)]): R += r
    d = pd.concat(R, ignore_index=True); print('files', len(L), 'quiet red dwarfs', len(d), round(time.time() - t0), 's'); d.sample(min(24000, len(d)), random_state=5).sort_values('source_id').reset_index(drop=True).to_parquet('data/dynamics/cut/md_quiet0.parquet')
