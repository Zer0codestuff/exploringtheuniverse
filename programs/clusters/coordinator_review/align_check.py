"""Coordinator check of the alignment node with an own statistic: axis tensor n n^T of every orbit, averaged over the two possible nodes, pairs inside one cluster,
null = every member replaced by one of its 40 nearest field orbits in sky position and log period. Injection: a share of members turned to a common axis."""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
D = 'nodes/binary-orbits-not-aligned-in-star-clusters/cache/'
o = pd.read_parquet(D + 'orbits.parquet').drop_duplicates('source_id')
o = o[(o.inclination_error < 20) & (o.pos_ascending_node_error < 20)]
m = pd.read_csv(D + 'members.tsv', sep='\t', comment='#', skiprows=0, dtype=str).iloc[2:]; m.columns = [c.strip() for c in m.columns]
m = m.apply(lambda s: s.str.strip()); m['GaiaDR3'] = pd.to_numeric(m.GaiaDR3, errors='coerce'); m['Prob'] = pd.to_numeric(m.Prob, errors='coerce'); m = m.dropna(); m['source_id'] = m.GaiaDR3.astype('int64')
allm = set(m.source_id); m = m[m.Prob > .5].drop_duplicates('source_id'); a = m.merge(o, on='source_id'); f = o[~o.source_id.isin(allm)]
print('orbits', len(o), 'members with orbit', len(a))
def tensor(i, O):
    i, O = np.radians(i), np.radians(O); T = 0
    for s in (0, np.pi):
        n = np.stack([np.sin(i) * np.sin(O + s), -np.sin(i) * np.cos(O + s), np.cos(i)], -1); T = T + np.einsum('ni,nj->nij', n, n) / 2
    return T - np.eye(3) / 3
def feat(d): r, q = np.radians(d.ra), np.radians(d.dec); return np.column_stack([np.cos(q) * np.cos(r), np.cos(q) * np.sin(r), np.sin(q), .05 * np.log10(d.period)])
tree = cKDTree(feat(f)); _, nb = tree.query(feat(a), k=41); F = tensor(f.inclination.values, f.pos_ascending_node.values); A = tensor(a.inclination.values, a.pos_ascending_node.values)
B = F[nb]; mu = B.mean(1); g = pd.factorize(a.ID)[0]; n = np.bincount(g); npair = (n * (n - 1) / 2).sum(); print('pairs', int(npair), 'clusters with a pair', (n > 1).sum())
def stat(T):
    T = T - mu; S = np.zeros((len(n), 3, 3)); np.add.at(S, g, T); return ((S ** 2).sum() - (T ** 2).sum()) / 2 / npair
rng = np.random.default_rng(3); k = np.arange(len(a)); null = np.array([stat(B[k, rng.integers(0, 41, len(a))]) for _ in range(400)]); s0 = stat(A)
print('pair agreement %.5f, null %.5f +- %.5f: %.2f sigma' % (s0, null.mean(), null.std(), (s0 - null.mean()) / null.std()))
for share in (.08, .15, .3):
    z = []
    for q in range(20):
        ax = rng.normal(size=(len(n), 3)); ax /= np.linalg.norm(ax, axis=1)[:, None]; T = B[k, rng.integers(0, 41, len(a))]; hit = rng.random(len(a)) < share; v = ax[g]; w = v * [-1, -1, 1]; V = (np.einsum('ni,nj->nij', v, v) + np.einsum('ni,nj->nij', w, w)) / 2 - np.eye(3) / 3
        z.append((stat(np.where(hit[:, None, None], V, T)) - null.mean()) / null.std())
    print('injected share %.2f: %.1f sigma (16 to 84%%: %.1f to %.1f)' % (share, np.median(z), *np.percentile(z, [16, 84])))
