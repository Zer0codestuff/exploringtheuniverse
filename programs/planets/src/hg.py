"""Hipparcos-Gaia mean proper motions (HGCA, Brandt 2021) tied to the DR4 frame -> out/hg.parquet (index sid: hra, hde, era, ede, rho, tH)"""
import sys, glob; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd
O = 'programs/planets/out/'
L = []
for f in sorted(glob.glob('data/planets/hg/*.tsv')):
    r = [l.rstrip('\n').split('\t') for l in open(f) if l.strip() and not l.startswith('#')]; L.append(pd.DataFrame(r[3:], columns=r[0]).apply(pd.to_numeric, errors='coerce'))
    ids = [int(x[r[0].index('Gaia')]) if x[r[0].index('Gaia')].strip() else 0 for x in r[3:]]; L[-1]['Gaia'] = ids
h = pd.concat(L).drop_duplicates('HIP').set_index('Gaia'); print('hgca', len(h))
P = pd.concat([x[['source_id', 'pmra', 'pmdec', 'ruwe', 'parallax', 'phot_g_mean_mag', 'ra', 'dec']] for x in (pd.read_parquet(f) for f in glob.glob('data/cache/tap/*.parquet')) if {'source_id', 'pmra', 'pmdec', 'ruwe', 'phot_g_mean_mag', 'parallax', 'ra', 'dec'} <= set(x.columns)]).fillna({'ruwe': 99.}).dropna().drop_duplicates('source_id').set_index('source_id').astype(float)
j = h.join(P, how='inner'); print('matched to DR4', len(j)); a, d = np.radians(j.ra), np.radians(j.dec); q0 = (j.chi2 < 6) & (j.ruwe < 1.15)
Y = np.r_[j.pmra - j.pmRAhg, j.pmdec - j.pmDEhg]; E = np.r_[np.hypot(j.e_pmRAhg, .02), np.hypot(j.e_pmDEhg, .02)]
z = np.zeros(len(j)); X = np.column_stack([np.r_[np.cos(a) * np.sin(d), -np.sin(a)], np.r_[np.sin(a) * np.sin(d), np.cos(a)], np.r_[-np.cos(d), z]]); q = np.r_[q0, q0]
for G0, G1 in ((3, 8), (8, 9.5), (9.5, 11), (11, 13)):
    k = q & np.r_[(j.phot_g_mean_mag > G0) & (j.phot_g_mean_mag <= G1)] .repeat(1) if False else q & np.tile((j.phot_g_mean_mag > G0) & (j.phot_g_mean_mag <= G1), 2)
    for it in range(4):
        p, *_ = np.linalg.lstsq(X[k] / E[k][:, None], Y[k] / E[k], rcond=None); r = (Y - X @ p) / E; k = k & (np.abs(r) < 4)
    print(G0, G1, 'N', k.sum() // 2, 'spin DR4-HG (mas/yr)', p.round(4), 'scatter/error %.2f' % (1.4826 * np.median(np.abs(r[k]))), 'before %.2f' % (1.4826 * np.median(np.abs((Y / E)[k]))))
k = q.copy()
for it in range(4): p, *_ = np.linalg.lstsq(X[k] / E[k][:, None], Y[k] / E[k], rcond=None); r = (Y - X @ p) / E; k = k & (np.abs(r) < 4)
s = max(1., 1.4826 * np.median(np.abs(r[k]))); c = X @ p; n = len(j); print('adopted spin', p.round(4), 'error inflation %.2f' % s)
o = pd.DataFrame(dict(hra=j.pmRAhg + c[:n], hde=j.pmDEhg + c[n:], era=s * np.hypot(j.e_pmRAhg, .01), ede=s * np.hypot(j.e_pmDEhg, .01), rho=j.pmRApmDEhg, tH=j.EpochRAhip - 2017.5, tG=j.EpochRAgaia - 2017.5, hip=j.HIP, pmra=j.pmra, pmdec=j.pmdec)); o['chi4'] = ((o.pmra - o.hra) / o.era) ** 2 + ((o.pmdec - o.hde) / o.ede) ** 2; o.to_parquet(O + 'hg.parquet')
print(o.loc[[2910909931633597312, 1071195187567668480]].T.round(3)); b = pd.read_parquet(O + 'b25k.parquet').set_index('sid'); x = o.join(b[['gj', 'S', 'lfap', 'S_acc', 'P0', 'known']], how='inner'); print('25 pc overlap', len(x), 'anomalous chi4>14:', (x.chi4 > 14).sum())
