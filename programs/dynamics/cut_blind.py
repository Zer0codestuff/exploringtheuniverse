"""Goal K, completeness of DR4 for dark companions beside red dwarfs: stage 1 lists red dwarfs with G < 16 that do not look single (ruwe > 1.2 or no parallax in gaia_source) from the bulk files; orbits of DR4 are kept as a control. -> data/dynamics/cut/blind0.parquet"""
import sys, time, concurrent.futures as cf, multiprocessing as mp, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, 'programs/allsky'); import remote
C = ['source_id', 'parallax', 'ruwe', 'phot_g_mean_mag', 'bp_rp']
def one(a):
    k, s = a
    for t in range(3):
        try:
            f, p = remote.footer(remote.CDN + k, s, 1 << 19)
            for x, y in remote.spans(p.metadata, set(C), range(p.metadata.num_row_groups), 1 << 16): f.add(x, remote.rng(remote.CDN + k, x, y))
            d = pq.ParquetFile(f).read(columns=C, use_threads=False).to_pandas(); d = d[(d.phot_g_mean_mag < 16) & (d.bp_rp > 1.7) & (d.bp_rp < 3.2)]; MG = d.phot_g_mean_mag + 5 * np.log10(d.parallax.clip(1e-3)) - 10; return d[d.parallax.isna() | ~(d.ruwe > 0) | ((d.ruwe > 1.2) & MG.between(8.2, 11.6))]
        except Exception as e: err = repr(e)[:200]
    print('FAILED', k, err, flush=True)
def batch(L):
    with cf.ThreadPoolExecutor(3) as ex: return [x for x in ex.map(one, L) if x is not None]
if __name__ == '__main__':
    F = pd.read_parquet('data/allsky/files_gs.parquet'); F = F[F.key.str.contains('/data/') & F.key.str.endswith('.parquet')]; L = list(zip(F.key, F['size'])); t0 = time.time(); R = []
    with mp.get_context('spawn').Pool(3, maxtasksperchild=20) as p:
        for i, r in enumerate(p.imap_unordered(batch, [L[j:j + 9] for j in range(0, len(L), 9)])):
            R += r
            if i % 50 == 49: print((i + 1) * 9, len(L), sum(map(len, R)), round(time.time() - t0), 's', flush=True)
    d = pd.concat(R, ignore_index=True); d.to_parquet('data/dynamics/cut/blind0.parquet'); print('DONE', len(d), d.parallax.isna().sum())
