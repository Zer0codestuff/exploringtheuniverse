"""Better light test for the halo project: absolute G predicted from colours (BP, G, RP, J, H, Ks, W1, W2, XP metallicity) with 10-fold boosted trees trained on stars without an astrometric signal (S < 15, DR4 single-star solution).
Equal twins have the colours of a single star but sit 0.75 mag above the prediction. -> data/planets/halo/light.parquet (dM2, local scatter s2)"""
import sys, os; sys.path.insert(0, '.'); import numpy as np, pandas as pd; from gdr4 import tap; from sklearn.ensemble import HistGradientBoostingRegressor
H = 'data/planets/halo/'; g = pd.read_parquet(H + 'host.parquet').drop_duplicates('source_id').set_index('source_id'); f = H + 'phot.parquet'
if not os.path.exists(f):
    ids = g.index.values; A, B, C = [], [], []
    for k in range(0, len(ids), 1200):
        q = ','.join(map(str, ids[k:k + 1200]))
        A.append(tap.tap(f"select source_id, phot_bp_mean_mag, phot_rp_mean_mag from gaiadr4.gaia_source where source_id in ({q})"))
        B.append(tap.tap(f"select n.source_id, t.h_m from gaiadr3.tmass_psc_xsc_best_neighbour as n join gaiadr3.tmass_psc_xsc_join as x on x.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid join gaiadr1.tmass_original_valid as t on t.designation=x.original_psc_source_id where n.source_id in ({q})"))
        C.append(tap.tap(f"select n.source_id, w.w1mpro, w.w1mpro_error, w.w2mpro, w.w2mpro_error, w.cc_flags from gaiadr3.allwise_best_neighbour as n join gaiadr1.allwise_original_valid as w on w.designation=n.original_ext_source_id where n.source_id in ({q})")); print(k, len(A[-1]), len(B[-1]), len(C[-1]), flush=True)
    u = [pd.concat(x).drop_duplicates('source_id').set_index('source_id') for x in (A, B, C)]; u[0].join(u[1]).join(u[2]).reset_index().to_parquet(f)
p = pd.read_parquet(f).set_index('source_id'); g = g.join(p); b = pd.read_parquet('programs/planets/out/halo_b.parquet').set_index('sid'); G = g.phot_g_mean_mag; K = g.ks_m.where(g.ks_msigcom < .06)
X = pd.DataFrame(dict(a=G - g.phot_rp_mean_mag, b=g.phot_bp_mean_mag - G, c=G - g.j_m, d=G - K, e=g.j_m - K, f=g.h_m - K, g=K - g.w1mpro, h=g.w1mpro - g.w2mpro, z=g.mh_xgboost, v=g.v)); MG = g.MG; y = MG
quiet = g.ruwe.lt(1.25) & (b.S.reindex(g.index) < 15) & g.ipd_frac_multi_peak.eq(0) & X.d.notna() & X.a.notna(); fold = np.random.default_rng(0).integers(0, 10, len(g)); P = np.full(len(g), np.nan)
for j in range(10): m = HistGradientBoostingRegressor(loss='absolute_error', max_iter=400, learning_rate=.05, min_samples_leaf=20, l2_regularization=1.).fit(X[quiet & (fold != j)], y[quiet & (fold != j)]); P[fold == j] = m.predict(X[fold == j])
g['dM2'] = np.where(X.a.notna() & X.d.notna(), MG - P, np.nan); r = g.dM2; rng = 1.5; s = lambda v: 1.4826 * np.median(abs(v - np.median(v)))
for c in ('halo', 'thick', 'thin'):
    k = quiet & g.cls.eq(c); print(c, k.sum(), 'scatter %.3f' % s(r[k]), 'share below -0.35: %.3f, below -0.45: %.3f, above +0.35: %.3f' % ((r[k] < -.35).mean(), (r[k] < -.45).mean(), (r[k] > .35).mean()))
g[['dM2']].join(X).assign(quiet=quiet).reset_index().to_parquet(H + 'light.parquet'); d = pd.read_pickle('programs/planets/out/halo_d.pkl').join(g[['dM2']]); q = d[d.det & d.P.between(100, 2500)]
B = [0, 5, 13, 25, 40, 80, 120, 200, 400, 2000]
for c in ('halo', 'thick', 'thin'): u = q[q.cls == c]; print(c, [(f'{a}-{e}', int(u.m.between(a, e).sum()), 'dark %d twin %d none %d' % ((u.dM2[u.m.between(a, e)] > -.35).sum(), (u.dM2[u.m.between(a, e)] <= -.35).sum(), u.dM2[u.m.between(a, e)].isna().sum())) for a, e in zip(B[:-1], B[1:])])
u = q[(q.m < 80) & (q.cls == 'halo')].sort_values('m'); print(u[['acc', 'feh', 'G', 'm', 'P', 'dM', 'dM2']].round(2).to_string())
