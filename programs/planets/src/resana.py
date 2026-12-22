"""Contrast limits from DR4 residual images: calibrate peak flux against catalogued neighbours, then compare hosts with controls of similar G and colour -> out/resana.csv"""
import sys; sys.path.insert(0, 'programs/planets/src'); from resimg import *; import json
s = json.load(open(O + 'resimg_sets.json')); cat = pd.read_parquet(O + 'cat.parquet'); cal = pd.read_parquet(O + 'resimg_cal.parquet'); P = pd.read_parquet(O + 'resimg.parquet').set_index('sid'); FX = lambda g: 10 ** (-.4 * (g - 25.8010)); L = []
for r in cal.itertuples():
    p = D + f'{r.sid}.fits'
    if not os.path.exists(p) or not .4 < r.sep < 1.35: continue
    f, e, dx, dy, px = load(r.sid); rr = np.hypot(dx, dy); k = abs(rr - 1e3 * r.sep) < 90; L.append((r.sid, r.ga, r.gb, r.sep, np.nanmax(np.where(k, f, -np.inf)) - np.median(f[(rr > 300) & np.isfinite(f)]), FX(r.gb)))
C = pd.DataFrame(L, columns='sid ga gb sep pk fl'.split()); C['eff'] = C.pk / C.fl; print('calibrators', len(C), 'peak/flux median %.2e, 16-84%% %.2e %.2e' % tuple(np.percentile(C.eff, [50, 16, 84]))); eff = C.eff.median(); out = []
for k, sid in s['T'].items():
    if sid not in P.index: continue
    G = cat.loc[sid].G if sid in cat.index else np.nan; q = P.loc[[x for x in s['C'][k] if x in P.index]]; gq = cat.G.reindex(q.index); F0 = FX(G); o = dict(star=k, G=round(G, 2), ncon=len(q))
    for a, b in RB:
        c = P.loc[sid][f'pk{a}'] / F0; cc = (q[f'pk{a}'] / FX(gq)).dropna(); lim = max(c, 0) / eff; o[f'{a}-{b}'] = '%.1f mag (rank %d/%d)' % (-2.5 * np.log10(max(lim, 1e-6)), (cc > c).sum() + 1, len(cc) + 1)
    out.append(o)
R = pd.DataFrame(out); R.to_csv(O + 'resana.csv', index=False); print('contrast (delta G) equivalent of the brightest residual in each ring [mas], and its rank among controls (1 = brightest)'); print(R.to_string(index=False))
