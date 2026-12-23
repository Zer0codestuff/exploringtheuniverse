"""Second pool for the brightness part of the group check: every quiet star with G < 16 and parallax above 2 mas in random files of the bulk Gaia source table, so complete in brightness at each distance (the first pool was matched in G and
parallax, which forces equal brightness). Metallicity from the archive by list. -> data/planets/cand/pool2.parquet      usage: candpool.py [files]"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; from gdr4 import tap; import numpy as np, pandas as pd, requests, time, re; from cdn import HOST; from datafusion import SessionContext, SessionConfig; from datafusion.object_store import Http
n = int(sys.argv[1]) if len(sys.argv) > 1 else 150; t = time.time(); txt = requests.get(HOST + '/Gaia/gdr4/GaiaSource/_data_file_sizes.txt', timeout=60).text; K = sorted(set(re.findall(r'[\w/=.]*GaiaSource_[0-9a-f_]+\.parquet', txt))); print(len(K), 'files, e.g.', K[0], flush=True)
p = 'datafusion.execution.parquet.'; c = SessionContext(SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '2')); c.register_object_store('https://', Http(HOST), 'cdn.gea.esac.esa.int'); R = []
for i, k in enumerate(np.random.default_rng(5).permutation(K)[:n]):
    m = re.search(r'GaiaSource_([0-9a-f]+)_(\d+)_', k); u = f'{HOST}/Gaia/gdr4/GaiaSource/data/region={m[1]}/sector_{m[2]}/' + k.split('/')[-1]
    try: c.register_parquet(f't{i}', u); d = c.sql(f"select source_id,phot_g_mean_mag,bp_rp,parallax,parallax_error,ruwe,ipd_frac_multi_peak from t{i} where phot_g_mean_mag<16 and parallax>2 and bp_rp>0.9 and ruwe<1.25").to_pandas(); c.deregister_table(f't{i}'); R.append(d)
    except Exception as e: print('ERR', k, str(e)[:120], flush=True); continue
    if i % 10 == 9: print(i + 1, sum(map(len, R)), f'{time.time() - t:.0f}s', flush=True)
d = pd.concat(R).drop_duplicates('source_id'); d['shell'] = np.digitize(d.parallax, [3.5, 5]); d = pd.concat([g.sample(min(len(g), 45000), random_state=0) for _, g in d.groupby('shell')]); I = d.source_id.tolist(); X = []; print('stars', len(d), flush=True)
for i in range(0, len(I), 2000): X.append(tap.tap(f"select source_id,mh_xgboost,teff_xgboost,logg_xgboost from external.xgboost_table1 where source_id in ({','.join(map(str, I[i:i + 2000]))})"))
d.merge(pd.concat(X), on='source_id').to_parquet('data/planets/cand/pool2.parquet'); print('POOL2 DONE', len(d), f'{time.time() - t:.0f}s')
