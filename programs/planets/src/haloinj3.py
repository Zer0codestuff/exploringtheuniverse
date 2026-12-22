"""Injections for the unbiased controls (halo_ids3.csv), same code as ebblind.py inject, appended to out/halo_inj.parquet"""
import os, sys; os.environ['SMP'] = 'halo'; sys.argv = ['x']; sys.path.insert(0, 'programs/planets/src'); from ebblind import *
if __name__ == '__main__':
    t = pd.read_parquet(TR).drop_duplicates(['sid', 'tid']); g = cat(); I = set(pd.read_csv(O + 'halo_ids3.csv').source_id); b_ = pd.read_parquet(O + 'halo_b.parquet'); I &= set(b_[b_.lfv > -2].sid); t = t[t.sid.isin(I)]; J = [(s, g.loc[s], b, 2) for s, b in t.groupby('sid') if s in g.index and len(b) >= 22]; print(len(J), flush=True); R = []
    with Pool(3) as p:
        for x in p.imap_unordered(inj, J, chunksize=2): R += x
    R = pd.DataFrame(R, columns='sid G plx M n P m e a inc S Pf mf ef incf af Sacc'.split()); o = pd.read_parquet(O + 'halo_inj1.parquet'); pd.concat([o[~o.sid.isin(R.sid)], R], ignore_index=True).to_parquet(O + 'halo_inj.parquet'); print('done', len(R))
