import sys; sys.path.insert(0, 'programs/planets/src'); from resimg import *; from gdr4.tap import tap, tap_async
T = dict(hd9986=2585856120791459584, gj371=3847128380281953664, gj362=1071195187567668480, gj10840=2910909931633597312, gj11200=5694679412448070528, gj10366=4725889546721486976, gj140b=62948174562535808, gj13056=6476864837612387584, gj10891=2886405528302243584, gj11049=2928420272788743296, gj4067=2091272352980851456, gj13305=1928108370769224576, gj11758=6143501502007380608, lead=1952802469918554368)
b = pd.read_parquet(O + 'b25k.parquet').drop_duplicates('sid').set_index('sid'); c = pd.read_parquet(O + 'cat.parquet'); q = b[(b.lfap > -1.5) & (b.rms1 < 1.6 * b.se) & (b.mpk < 1.5)]
acc = pd.read_parquet(O + 'accctl.parquet'); acc = acc if 'sid' in acc else acc.reset_index(); C = {}
for k, s in T.items():
    G, col = (c.loc[s].G, c.loc[s].C) if s in c.index else tuple(tap(f'select phot_g_mean_mag as g, bp_rp as c from gaiadr4.gaia_source where source_id={s}').iloc[0].astype(float))
    if k == 'hd9986': L = acc.assign(d=abs(acc.G - G) + abs(acc.C - col)).sort_values('d')
    else: L = q.assign(d=abs(q.G - G) + abs(q.C - col)).reset_index().sort_values('d')
    L = L[L.sid != s].head(24 if k in ('hd9986', 'gj371', 'gj362', 'gj10840') else 8); C[k] = [int(x) for x in L.sid]; print(k, s, round(G, 2), round(col, 2), 'controls G', L.G.min().round(2), L.G.max().round(2), flush=True)
from scipy.spatial import cKDTree
g = c[c.G.notna() & c.ra.notna()]; u = np.column_stack([np.cos(np.radians(g.dec)) * np.cos(np.radians(g.ra)), np.cos(np.radians(g.dec)) * np.sin(np.radians(g.ra)), np.sin(np.radians(g.dec))]); pr = cKDTree(u).query_pairs(1.4 / 206265, output_type='ndarray'); a, d = pr[:, 0], pr[:, 1]; sw = g.G.values[a] > g.G.values[d]; a, d = np.where(sw, d, a), np.where(sw, a, d); nb = pd.DataFrame(dict(sid=g.index.values[a], ga=g.G.values[a], gb=g.G.values[d], sep=206265 * np.linalg.norm(u[a] - u[d], axis=1))); nb = nb[(nb.sep > .4) & (nb.sep < 1.35)].drop_duplicates('sid'); print('calibrators', len(nb), flush=True); nb = nb.sort_values('gb').iloc[np.linspace(0, len(nb) - 1, min(len(nb), 48)).astype(int)]; nb.to_parquet(O + 'resimg_cal.parquet')
get(list(T.values()) + sum(C.values(), []) + nb.sid.tolist()); import json; json.dump(dict(T=T, C=C), open(O + 'resimg_sets.json', 'w'))
R = [prof(int(s)) for s in dict.fromkeys(list(T.values()) + sum(C.values(), []) + nb.sid.tolist()) if os.path.exists(D + f'{int(s)}.fits')]; pd.DataFrame(R).to_parquet(O + 'resimg.parquet'); print('profiles', len(R))
