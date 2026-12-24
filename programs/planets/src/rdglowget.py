"""Goal I, question 2: photometry for the glow test. Single red dwarfs (training) from random sky cells and all orbit hosts of rdsel.parquet: G BP RP, 2MASS, synthetic B g u -> data/planets/hv/glow.parquet (heavy stars marked, not looked at)"""
import sys, time; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd; from gdr4 import tap; D = 'data/planets/hv/'
def ask(q, f=tap.tap):
    for t in range(6):
        try: return f(q)
        except Exception as e: print(str(e)[-150:], flush=True); time.sleep(10)
rng = np.random.default_rng(77); cells = rng.permutation(3072)[:90]; s = 2 ** 51; T = []   # level 4 cells (12*4^4): source_id >> 51
for i in range(0, 90, 6):
    r = ' or '.join(f'g.source_id between {int(c) * s} and {int(c + 1) * s - 1}' for c in cells[i:i + 6])
    q = ask(f"select g.source_id, g.parallax, g.parallax_error, g.pmra, g.pmdec, g.b, g.ruwe, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.phot_g_mean_flux, g.phot_bp_mean_flux, g.phot_rp_mean_flux, g.phot_bp_mean_flux_over_error as bpsn, g.phot_rp_mean_flux_over_error as rpsn, g.phot_bp_n_blended_transits as bpbl, g.phot_bp_n_obs as bpn from gaiadr4.gaia_source as g where ({r}) and g.parallax between 2.5 and 14 and g.parallax_over_error > 20 and g.phot_g_mean_mag < 18.7 and g.phot_g_mean_mag + 5*log10(g.parallax/100) between 7.3 and 14 and g.ruwe < 1.15", tap.tap_async)
    if q is not None: T.append(q); print(i, len(q), flush=True)
t = pd.concat(T).drop_duplicates('source_id'); t = t.sample(min(len(t), 16000), random_state=1); print('training', len(t), flush=True); S = pd.read_parquet(D + 'rdsel.parquet'); S = S[~S.wdhost.astype(bool)]; I = S.index.tolist(); H = []
for i in range(0, len(I), 800): H.append(ask(f"select g.source_id, g.ruwe, g.pmra, g.pmdec, g.b, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.phot_g_mean_flux, g.phot_bp_mean_flux, g.phot_rp_mean_flux, g.phot_bp_mean_flux_over_error as bpsn, g.phot_rp_mean_flux_over_error as rpsn, g.phot_bp_n_blended_transits as bpbl, g.phot_bp_n_obs as bpn from gaiadr4.gaia_source as g where g.source_id in ({','.join(map(str, I[i:i + 800]))})"))
h = pd.concat(H).set_index('source_id').join(S[['parallax', 'parallax_error']]).reset_index(); a = pd.concat([t.assign(kind='train'), h.assign(kind='orbit')], ignore_index=True).drop_duplicates('source_id', keep='last').set_index('source_id'); J = a.index.tolist(); M, G = [], []
for i in range(0, len(J), 700):
    ids = ','.join(map(str, J[i:i + 700])); M.append(ask('select n.source_id, t.j_m, t.j_msigcom, t.h_m, t.h_msigcom, t.ks_m, t.ks_msigcom, t.ph_qual, n.angular_distance, n.number_of_mates from gaiadr3.tmass_psc_xsc_best_neighbour as n join gaiadr3.tmass_psc_xsc_join as x on x.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid join gaiadr1.tmass_original_valid as t on t.designation=x.original_psc_source_id where n.source_id in (' + ids + ')')); G.append(ask(f'select source_id, b_jkc_flux, b_jkc_flux_error, u_jkc_flux, u_jkc_flux_error, g_sdss_flux, g_sdss_flux_error, v_jkc_flux, v_jkc_flux_error, b_jkc_flag, u_jkc_flag from gaiadr4.synthetic_photometry_gspc where source_id in ({ids})')); print('phot', i, flush=True)
for X in (M, G): a = a.join(pd.concat([x for x in X if x is not None and len(x)]).drop_duplicates('source_id').set_index('source_id'))
a.to_parquet(D + 'glow.parquet'); print(a.groupby('kind')[['ks_m', 'b_jkc_flux', 'u_jkc_flux', 'g_sdss_flux']].agg(lambda x: x.notna().mean()).round(2).to_string()); print('GLOWGET DONE')
