"""Repair of the halo sample: stars that DR4 solved as binaries have astrometric_matched_transits = 0 and no RUWE in gaia_source, so the transit cut in halosel.py removed every one of them.
Adds (a) all such stars that pass the same halo cuts and (b) such stars around each thick and thin control, drawn with the local odds null / not null among the 60 nearest pool stars in (G, distance, colour), so that the
controls are an unbiased draw from their full pools. -> data/planets/halo/sel2.parquet, out/halo_ids2.csv"""
s = open('programs/planets/src/halosel.py').read(); s = s.replace("(g.astrometric_matched_transits >= 30)", "((g.astrometric_matched_transits >= 30) | g.ruwe.isna())"); i = s.index("h = f[H].copy()"); j = s.index("def many("); exec(s[:i]); M_ = s[j:s.index("x = many(")]
old = pd.read_parquet(D + 'sel.parquet'); rng = np.random.default_rng(11); new = f[H & f.ruwe.isna()].copy(); new['cls'], new['match'], new['mdist'] = 'halo', new.source_id, 0.; chk = f[H & f.ruwe.notna()].source_id; print('old halo reproduced', chk.isin(old[old.cls == 'halo'].source_id).mean(), len(chk), 'new halo', len(new)); out = [new]
from scipy.spatial import cKDTree; ft = lambda x: np.column_stack([x.phot_g_mean_mag / .25, np.log10(x.parallax) / .05, x.bp_rp.fillna(1.) / .3])
for nm, P in (('thick', f[T]), ('thin', g[g.v < 50])):
    c = old[old.cls == nm]; nu = P.ruwe.isna().values; t = cKDTree(ft(P)); d, k = t.query(ft(c), k=60); p = nu[k].mean(1); print(nm, 'null share near controls', p.mean().round(3), 'expected additions', (p / (1 - p)).sum().round(0)); used = set(); R = []
    for a, (o, kk) in enumerate(zip(p / (1 - p), k)):
        z = [q for q in kk if nu[q] and q not in used]
        for q in z[:rng.poisson(o)]: used.add(q); R.append((q, c.source_id.values[a]))
    x = P.iloc[[r[0] for r in R]].copy(); x['cls'], x['match'], x['mdist'] = nm, [r[1] for r in R], 0.; out.append(x); print(nm, 'added', len(x))
s = pd.concat(out, ignore_index=True); ids = s.source_id.unique(); print(len(ids)); exec(M_); x = many('external.xgboost_table1', 'source_id,mh_xgboost,teff_xgboost,logg_xgboost'); r = many('gaiadr4.ap_rvs', 'source_id,mh_gspspec_calib,mh_gspspec_lower,mh_gspspec_upper,alphafe_gspspec_calib,teff_gspspec,logg_gspspec'); n = many('gaiadr4.gaia_source', 'source_id,phot_g_n_obs,visibility_periods_used')
s = s.merge(x.drop_duplicates('source_id'), on='source_id', how='left').merge(r.drop_duplicates('source_id'), on='source_id', how='left').merge(n.drop_duplicates('source_id'), on='source_id', how='left'); print('G observations / 9 below 30:', (s.phot_g_n_obs / 9 < 30).groupby(s.cls).sum().to_dict()); s = s[s.phot_g_n_obs / 9 >= 30]
s.to_parquet(D + 'sel2.parquet'); pd.DataFrame(dict(source_id=s.source_id.unique())).to_csv('programs/planets/out/halo_ids2.csv', index=False); print(s.cls.value_counts().to_dict(), 'ASOI-06879', (s.source_id == 4808236061335548544).any())
