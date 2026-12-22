"""Second repair of the halo comparison: stars with NULL parallax in gaia_source (nullplx.py). Halo: all that pass the same cuts. Controls: drawn with the local odds null / present among the 60 nearest stars of the full pool in (G, log distance), and one
thick and one thin star for every added halo star. -> data/planets/halo/sel4.parquet, out/halo_ids4.csv"""
s = open('programs/planets/src/halosel.py').read(); s = s.replace("(g.astrometric_matched_transits >= 30)", "((g.astrometric_matched_transits >= 30) | g.ruwe.isna())")
s = s.replace("g = pd.read_parquet(D + 'pool.parquet').drop_duplicates('source_id').reset_index(drop=True)", "p_ = pd.read_parquet(D + 'pool.parquet').drop_duplicates('source_id'); n_ = pd.read_parquet(D + 'nullpool.parquet').drop_duplicates('source_id'); n_ = n_[~n_.source_id.isin(p_.source_id) & (n_.phot_g_mean_mag < 16)]; print('null-parallax stars', len(n_), 'with S/N > 20', (n_.parallax / n_.parallax_error > 20).sum()); g = pd.concat([p_.assign(np_=False), n_[[c for c in p_.columns if c in n_]].assign(np_=True, astrometric_matched_transits=n_.mt5)], ignore_index=True)")
i = s.index("h = f[H].copy()"); j = s.index("def many("); exec(s[:i]); M_ = s[j:s.index("x = many(")]
from scipy.spatial import cKDTree; rng = np.random.default_rng(13); ft = lambda x: np.column_stack([x.phot_g_mean_mag / .25, np.log10(x.parallax) / .05]); new = f[H & f.np_].copy(); new['cls'], new['match'] = 'halo', new.source_id; out = [new]; c0 = pd.read_parquet(D + 'sel3.parquet')
print('halo stars added', len(new), 'to', (H & ~f.np_).sum())
for nm, P in (('thick', f[T]), ('thin', g[g.v < 50])):
    nu = P.np_.values; t = cKDTree(ft(P)); c = c0[c0.cls == nm + '2']; d, k = t.query(ft(c), k=60); p = nu[k].mean(1); used = set(); R = []
    for a, (o, kk) in enumerate(zip(p / (1 - p), k)):
        for q in [q for q in kk if nu[q] and q not in used][:rng.poisson(o)]: used.add(q); R.append((q, c.source_id.values[a]))
    n1 = len(R); d, k = t.query(ft(new), k=25); hv = set(c0.source_id)
    for a in range(len(new)):
        z = [q for q in k[a] if q not in used and P.source_id.values[q] not in hv]; q = rng.choice(z); used.add(q); R.append((q, new.source_id.values[a]))
    x = P.iloc[[r[0] for r in R]].copy(); x['cls'], x['match'] = nm + '2', [r[1] for r in R]; out.append(x); print(nm, 'null share of the pool', nu.mean().round(4), 'near the controls', p.mean().round(4), 'added by odds', n1, 'for new halo stars', len(R) - n1)
s = pd.concat(out, ignore_index=True).drop_duplicates('source_id'); ids = s.source_id.unique(); exec(M_); x = many('external.xgboost_table1', 'source_id,mh_xgboost,teff_xgboost,logg_xgboost'); r = many('gaiadr4.ap_rvs', 'source_id,mh_gspspec_calib,mh_gspspec_lower,mh_gspspec_upper,alphafe_gspspec_calib,teff_gspspec,logg_gspspec'); n = many('gaiadr4.gaia_source', 'source_id,phot_g_n_obs')
for t in (x, r, n): s = s.merge(t.drop_duplicates('source_id'), on='source_id', how='left')
s = s[~(s.phot_g_n_obs / 9 < 30)]; s.to_parquet(D + 'sel4.parquet'); pd.DataFrame(dict(source_id=s.source_id.unique())).to_csv('programs/planets/out/halo_ids4.csv', index=False); print(s.groupby('cls').np_.agg(['size', 'sum']))
