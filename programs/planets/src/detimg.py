"""Images for every detection used in the occurrence rate, and for known close pairs (Marquart 2026) as validation of the residual-image test; then epoch-image pair fits (G < 13)."""
import sys; sys.path.insert(0, 'programs/planets/src'); from resimg import *; import pairs as PR, json, subprocess
d = pd.read_parquet(O + 'occ_det.parquet'); t = pd.read_parquet('data/planets/pairs/gaia_dr4_pairs_c85a558/catalogue/gaia_pairs.parquet', columns=['source_id', 'g', 'bp_rp', 'parallax', 'rho', 'dG', 'cls', 'dchi2_win', 'warn'])
k = t[(t.cls == 'pair') & (t.parallax > 20) & t.g.between(9, 13) & t.rho.between(45, 240) & (t.dG < 2)]; k = k.assign(b=pd.cut(k.rho, [45, 70, 110, 160, 240])).groupby('b', observed=True).head(5); k = k.drop(columns='b'); k.to_parquet(O + 'known_pairs.parquet'); print(len(d), 'detections', len(k), 'known pairs', flush=True)
get(d.sid.tolist() + k.source_id.tolist()); P = pd.DataFrame([prof(int(s)) for s in d.sid.tolist() + k.source_id.tolist() if os.path.exists(D + f'{int(s)}.fits')]); P.to_parquet(O + 'detimg.parquet'); print('profiles', len(P), flush=True)
R = []
for r in d[d.G < 13].itertuples():
    s = int(r.sid); PR.S[s] = (r.gj, r.G, r.C); f = PR.W + f'img/{s}.parquet'
    if not os.path.exists(f): subprocess.run([PR.PY, 'scripts/dza.py', 'EpochImage', PR.W + 'img', str(s)], cwd=PR.C, env=PR.env, capture_output=True)
    if os.path.exists(f): R.append(dict(sid=s, gj=r.gj, G=r.G, C=r.C, **PR.fit(s, [], 'base'))); print(R[-1], flush=True); pd.DataFrame(R).to_parquet(O + 'detpairs.parquet')
