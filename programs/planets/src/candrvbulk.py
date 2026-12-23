"""DR4 epoch velocities of the decided candidates from the bulk files (DataLink gives no answer for blocks) -> data/planets/cand/epochrv.parquet    usage: candrvbulk.py [nthreads]"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import re, time, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; from cdn import HOST; from datafusion import SessionContext, SessionConfig; from datafusion.object_store import Http
O = 'programs/planets/out/'; w = pd.read_parquet(O + 'candfinal.parquet'); R = pd.read_parquet('data/planets/cand/rvcat.parquet'); I = [s for s in w.index[w.verdict.isin(['single', 'pair'])] if R.rv_nb_transits.get(s, 0) > 0]; T = 'RvsEpochParametersSingle'; t0 = time.time()
txt = requests.get(f'{HOST}/Gaia/gdr4/Spectroscopy/{T}/_data_file_sizes.txt', timeout=60).text; K = sorted(set(re.findall(rf'{T}_[0-9a-b]\d*_\d+_\d+\.parquet', txt))); reg = {}
for k in K: reg.setdefault(k.split('_')[1], []).append(k)
def code(s): p = s >> 59; b = '0123456789ab'[p]; x = (s >> 35) & ((1 << 24) - 1); return b + ''.join(str((x >> (22 - 2 * i)) & 3) for i in range(6))
J = {}
for s in I:
    c = code(int(s)); r = next((c[:n] for n in range(1, 8) if c[:n] in reg), None)
    for k in reg.get(r, []): J.setdefault(k, []).append(int(s))
print(len(K), 'files', len(I), 'stars', len(J), 'files needed', flush=True); p = 'datafusion.execution.parquet.'
c = SessionContext(SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '1')); c.register_object_store('https://', Http(HOST), 'cdn.gea.esac.esa.int')
def go(a):
    k, ids = a; m = k.split('_')
    for q in range(4):
        try: n = f"t{abs(hash((k, q)))}"; c.register_parquet(n, f'{HOST}/Gaia/gdr4/Spectroscopy/{T}/data/region={m[1]}/sector_{m[2]}/{k}'); d = c.sql(f"select * from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); c.deregister_table(n); return d
        except Exception as e: err = str(e)[:150]; time.sleep(2 * 2 ** q)
    print('ERR', k, err, flush=True); return pd.DataFrame()
out = []
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as ex:
    for i, d in enumerate(ex.map(go, J.items())):
        out.append(d)
        if i % 100 == 99: print(i + 1, sum(map(len, out)), f'{time.time() - t0:.0f}s', flush=True)
d = pd.concat(out); d.to_parquet('data/planets/cand/epochrv.parquet'); print('RV DONE', len(d), d.source_id.nunique(), f'{time.time() - t0:.0f}s'); print(d.iloc[0].to_string()[:3000])
