"""DR4 epoch velocities for the orbit test from the bulk files -> data/planets/orb/epochrv/part_*.parquet    usage: orbrvget.py [nthreads]"""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import re, os, time, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; from cdn import HOST; from datafusion import SessionContext, SessionConfig; from datafusion.object_store import Http
D = 'data/planets/orb/'; a = pd.read_parquet(D + 'tab.parquet'); rng = np.random.default_rng(5); b = ~a.rv_assumed_sb2.fillna(False).astype(bool); s = a[b & (a.snr > .5) & a.m2.between(5, 80) & (a.cls != 'other')]; g = a[a.gold & a.rv_nb_transits.notna()]; c = a[b & (a.snr > 2) & a.m2.between(80, 150) & (a.cls != 'other')]; c = c.groupby('cls', group_keys=False).apply(lambda x: x.sample(min(len(x), 1500), random_state=1)); l = a[b & (a.snr > .3) & (a.m2 < 5)]
I = sorted(set(s.index) | set(g.index) | set(c.index) | set(l.index)); print('stars', len(I), 'main', len(s), 'gold', len(g), 'heavier', len(c), 'below 5', len(l), flush=True); T = 'RvsEpochParametersSingle'; t0 = time.time(); C = 'source_id transit_id rv_validity_flag rv_assumed_sb2 radial_velocity radial_velocity_error obs_time_rv obs_time_bary_corr vbroad vbroad_error rv_outlier_probability'
txt = requests.get(f'{HOST}/Gaia/gdr4/Spectroscopy/{T}/_data_file_sizes.txt', timeout=60).text; K = sorted(set(re.findall(rf'{T}_[0-9a-bA-B]\d*_\d+_\d+\.parquet', txt))); reg = {}
for k in K: reg.setdefault(k.split('_')[1].lower(), []).append(k)
def code(s): p = s >> 59; b = '0123456789ab'[p]; x = (s >> 35) & ((1 << 24) - 1); return b + ''.join(str((x >> (22 - 2 * i)) & 3) for i in range(6))
J = {}
for s_ in I:
    q = code(int(s_)); r = next((q[:n] for n in range(1, 8) if q[:n] in reg), None)
    for k in reg.get(r, []): J.setdefault(k, []).append(int(s_))
os.makedirs(D + 'epochrv', exist_ok=True); print(len(K), 'files', len(J), 'needed', flush=True); p = 'datafusion.execution.parquet.'
c = SessionContext(SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '1')); c.register_object_store('https://', Http(HOST), 'cdn.gea.esac.esa.int')
def go(a):
    k, ids = a; m = k.split('_'); o = D + 'epochrv/' + k
    if os.path.exists(o): return 0
    for q in range(5):
        try: n = f"t{abs(hash((k, q)))}"; c.register_parquet(n, f'{HOST}/Gaia/gdr4/Spectroscopy/{T}/data/region={m[1]}/sector_{m[2]}/{k}'); d = c.sql(f"select {C.replace(' ', ',')} from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); c.deregister_table(n); d.to_parquet(o); return len(d)
        except Exception as e: err = str(e)[:150]; time.sleep(2 * 2 ** q)
    print('ERR', k, err, flush=True); return 0
N = 0
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
    for i, n in enumerate(ex.map(go, J.items())):
        N += n
        if i % 100 == 99: print(i + 1, N, f'{time.time() - t0:.0f}s', flush=True)
print('RVGET DONE', N, f'{time.time() - t0:.0f}s')
