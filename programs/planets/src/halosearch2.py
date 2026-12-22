"""Blind search of the repaired part of the halo sample (halo_ids2.csv), appended to out/halo_b.parquet; first pass kept as halo_b1.parquet"""
import os, sys; os.environ['SMP'] = 'halo'; sys.path.insert(0, 'programs/planets/src'); from ucdblind import *; import shutil
if __name__ == '__main__':
    g = cat(); t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); I = set(pd.read_csv(O + 'halo_ids2.csv').source_id); t = t[t.sid.isin(I)]; J = [(s, g.loc[s], b, 100) for s, b in t.groupby('sid') if s in g.index and len(b) >= 22]; print(len(J), flush=True)
    with Pool(3) as p: R = pd.DataFrame(list(p.imap_unordered(one, J, chunksize=2)))
    if not os.path.exists(O + 'halo_b1.parquet'): shutil.copy(O + 'halo_b.parquet', O + 'halo_b1.parquet')
    b = pd.concat([pd.read_parquet(O + 'halo_b1.parquet'), R], ignore_index=True).drop_duplicates('sid', keep='last'); b.to_parquet(O + 'halo_b.parquet'); print('done', len(R), len(b))
