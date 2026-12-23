"""Pool of quiet stars for the group check of the image test: same table and cuts for hosts and controls. -> data/planets/cand/{pool,hostphot}.parquet"""
import sys; sys.path.insert(0, '.'); from gdr4 import tap; import pandas as pd, numpy as np; D = 'data/planets/cand/'; R = []
sel = "g.source_id,g.phot_g_mean_mag,g.bp_rp,g.parallax,g.parallax_error,g.ruwe,g.ipd_frac_multi_peak,g.astrometric_matched_transits,x.mh_xgboost,x.teff_xgboost,x.logg_xgboost"
for a, b in ((0, 9), (9, 10.5), (10.5, 11.5), (11.5, 12.3), (12.3, 13), (13, 13.6), (13.6, 14.2), (14.2, 14.8), (14.8, 15.4), (15.4, 16)):
    d = tap.tap_async(f"select top 60000 {sel} from gaiadr4.gaia_source as g join external.xgboost_table1 as x on x.source_id=g.source_id where g.phot_g_mean_mag between {a} and {b} and g.parallax>{2 if b < 12 else 3} and g.ruwe<1.25"); R.append(d); print(a, b, len(d), flush=True)
pd.concat(R).to_parquet(D + 'pool.parquet')
L = pd.read_csv('programs/planets/out/win_cand.csv'); ids = L.source_id[L.role == 'target'].tolist(); K = [tap.tap(f"select {sel} from gaiadr4.gaia_source as g join external.xgboost_table1 as x on x.source_id=g.source_id where g.source_id in ({','.join(map(str, ids[i:i + 800]))})") for i in range(0, len(ids), 800)]; pd.concat(K).to_parquet(D + 'hostphot.parquet'); print('hosts', sum(map(len, K)))
