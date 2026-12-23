"""Velocity data of the candidates and their quiet controls: DR4 catalogue columns and epoch velocities of the decided ones -> data/planets/cand/rvcat.parquet, cache EPOCH_PARAMETERS_RVS_SINGLE"""
import sys; sys.path.insert(0, '.'); import pandas as pd; from gdr4 import tap, epochs; O = 'programs/planets/out/'; D = 'data/planets/cand/'; w = pd.read_parquet(O + 'candfinal.parquet'); M = pd.read_parquet(D + 'match.parquet')
I = sorted(set(w.index) | set(M.source_id)); R = [tap.tap(f"select source_id,radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,rv_single_outlier_probability,vbroad,vbroad_error,vbroad_nb_transits,grvs_mag,rvs_spec_sig_to_noise,rv_assumed_sb2,rv_invalid_reason,has_systemic_rv,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where source_id in ({','.join(map(str, I[i:i + 1500]))})") for i in range(0, len(I), 1500)]
R = pd.concat(R).drop_duplicates('source_id').set_index('source_id'); R.to_parquet(D + 'rvcat.parquet'); print(len(I), len(R), R.radial_velocity_error.notna().sum(), R.vbroad.notna().sum(), flush=True)
k = list(w.index[(w.verdict == 'single') & (w.orbit_ok == 'yes') & (w.mp < 13)]); k += [x for x in w.index[w.verdict.isin(['single', 'pair'])] if x not in set(k)]; k = [s for s in k if R.rv_nb_transits.get(s, 0) > 0]; print('epoch velocities wanted', len(k), flush=True); import time
for r in range(6):                                                 # small blocks: 50 sources per request gave no answer
    bad = 0
    for i in range(0, len(k), 15):
        try: epochs.fetch(k[i:i + 15], 'EPOCH_PARAMETERS_RVS_SINGLE', chunk=15, retries=2)
        except Exception as e: bad += 1; print(i, repr(e)[:90], flush=True); time.sleep(20)
        if i % 150 == 0: print(i, 'of', len(k), flush=True)
    if not bad: break
print('RV DONE', bad)
