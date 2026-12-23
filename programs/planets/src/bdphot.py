"""Photometry of the low mass hosts (goal B2) -> data/planets/bd/host.parquet"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd, time; from gdr4 import tap; D = 'data/planets/'; a = pd.read_parquet(D + 'orb/tab.parquet'); h = pd.read_parquet(D + 'bd/heavy.parquet')
h['pr'] = h.solution_type.map({'OrbitalAlternative': 0, 'Orbital': 1, 'OrbitalPoorlyConstrained': 2}); h = h[h.pr.notna()].sort_values(['source_id', 'pr'], kind='stable').drop_duplicates('source_id').set_index('source_id').drop(columns='pr'); h['sig'] = h.semi_major_axis / h.semi_major_axis_error; h['heavy'] = True; k = a[a.cls != 'SB1'].copy(); k['heavy'] = False; u = pd.concat([k, h[~h.index.isin(k.index)]]); u = u[((u.m1 < .62) | u.m1.isna()) & (u.sig > 8) & (u.parallax > 2)]; u['cls'] = u.cls.fillna(u.solution_type.map({'OrbitalAlternative': 'OA', 'Orbital': 'Orbital', 'OrbitalPoorlyConstrained': 'Poorly'})); I = u.index.tolist(); print('hosts', len(I), 'heavy', u.heavy.sum(), 'no m1', u.m1.isna().sum(), flush=True); from bdfore import amax
def get(ids, sql, n=1500):
    R = []
    for i in range(0, len(ids), n):
        q = ','.join(map(str, ids[i:i + n]))
        for t in range(6):
            try: R.append(tap.tap(sql + f' where {"n" if " as n" in sql else "g"}.source_id in ({q})')); break
            except Exception as e: print(str(e)[-150:], flush=True); time.sleep(10)
        if i // n % 10 == 0: print(i, len(ids), flush=True)
    return pd.concat(R).drop_duplicates('source_id').set_index('source_id')
from bdfore import MG as MGm; r0 = u.semi_major_axis / u.parallax / (u.period / 365.25) ** (2 / 3) / amax(MGm(u.m1.clip(.08, .6).fillna(.3))); rn = np.random.default_rng(4).random(len(u)) < .04; u = u[(u.m1.between(.08, .5) & (r0 > .8)) | u.m1.isna() | (rn & (u.m1 < .5))]; I = u.index.tolist(); print('kept (published host mass says close to the cap, or random 4%)', len(I), flush=True)      # brightness from the published luminosity mass
u = u.join(get(I, 'select g.source_id, g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.l, g.b from gaiadr4.gaia_source as g')); u['MG'] = u.phot_g_mean_mag + 5 * np.log10(u.parallax / 100); u['RG'] = u.semi_major_axis / u.parallax / (u.period / 365.25) ** (2 / 3) / amax(u.MG); u.to_parquet(D + 'bd/host_g.parquet'); k = u.MG.between(9.3, 14.3) & (u.sig > 10); rnd = ~(r0.reindex(u.index) > .8); J = u.index[k & ((u.RG > .85) | rnd)]; print('in range', k.sum(), 'for 2MASS', len(J), flush=True); u['rnd'] = rnd
u = u.join(get(J.tolist(), 'select n.source_id, t.ks_m, t.ks_msigcom, t.j_m, t.h_m, t.ph_qual, n.angular_distance from gaiadr3.tmass_psc_xsc_best_neighbour as n join gaiadr3.tmass_psc_xsc_join as x on x.clean_tmass_psc_xsc_oid=n.clean_tmass_psc_xsc_oid join gaiadr1.tmass_original_valid as t on t.designation=x.original_psc_source_id', 600)); u.to_parquet(D + 'bd/host.parquet'); print(len(u), u.phot_g_mean_mag.notna().sum(), u.ks_m.notna().sum(), 'PHOT DONE')
