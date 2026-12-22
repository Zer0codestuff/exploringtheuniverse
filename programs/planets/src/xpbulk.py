"""DR4 XP coefficients of chosen sources from the bulk parquet files (range reads). usage: xpbulk.py ids.csv [threads]
Files are sorted by source_id inside a region and regions are prefix codes, so the key order is the source_id order: binary search on footers.
output: data/planets/halo/xp4.parquet (source_id, bp 55 coefs+errors, rp 55 coefs+errors, relevant bases)"""
import sys, os, json, time, threading, numpy as np, pandas as pd
sys.path.insert(0, 'programs/allsky'); import remote
from concurrent.futures import ThreadPoolExecutor
K = sorted(json.load(open('data/planets/halo/xpkeys.json'))); OUT = 'data/planets/halo/xp4.parquet'
reg = [k.split('region=')[1].split('/')[0] for k, _ in K]
def lo(r): return (int(r[0], 16) * 4 ** (len(r) - 1) + int(r[1:] or "0", 4)) << (59 - 2 * (len(r) - 1))
R = {}
for i, r in enumerate(reg): R.setdefault(r, [i, i])[1] = i
names = sorted(R, key=lo); los = np.array([lo(r) for r in names]); C = {}; F = {}; L = threading.Lock()
def foot(i):
    if i not in C:
        f, p = remote.footer(remote.CDN + K[i][0], int(K[i][1]), 1 << 16); m = p.metadata
        C[i] = (m.row_group(0).column(0).statistics.min, m.row_group(m.num_row_groups - 1).column(0).statistics.max)
    return C[i]
def find(s):
    r = names[np.searchsorted(los, s, 'right') - 1]; a, b = R[r]
    while a < b:
        m = (a + b + 1) // 2
        if foot(m)[0] <= s: a = m
        else: b = m - 1
    return a if foot(a)[0] <= s <= foot(a)[1] else None
COL = 'source_id bp_coefficients bp_coefficient_errors rp_coefficients rp_coefficient_errors bp_n_relevant_bases rp_n_relevant_bases bp_n_measurements'.split()
import cdn
def read(a):
    i, ids = a
    for k in range(4):
        try:
            c = cdn.ctx(); n = f't{i}_{k}'; c.register_parquet(n, f'{cdn.HOST}/{K[i][0]}')
            d = c.sql(f"select {','.join(COL)} from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); c.deregister_table(n); return d
        except Exception as e: err = str(e)[:150]; time.sleep(2 ** k)
    print('ERR', i, err, flush=True)
if __name__ == '__main__':
    ids = pd.read_csv(sys.argv[1]).source_id.astype('int64').tolist(); old = pd.read_parquet(OUT) if os.path.exists(OUT) else None
    if old is not None: ids = [s for s in ids if s not in set(old.source_id)]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 24; t = time.time(); cdn.ctx()
    with ThreadPoolExecutor(n) as ex: w = list(ex.map(find, ids))
    J = {}
    for s, i in zip(ids, w):
        if i is not None: J.setdefault(i, []).append(s)
    print(len(ids), 'ids', len(J), 'files', w.count(None), 'not found', f'{time.time()-t:.0f}s', flush=True); res = [old] if old is not None else []
    def save(): d = pd.concat(res, ignore_index=True); d.to_parquet(OUT); return len(d)
    with ThreadPoolExecutor(min(n, 12)) as ex:
        for j, d in enumerate(ex.map(read, J.items())):
            if d is not None: res.append(d)
            if j % 300 == 299: print(j + 1, save(), f'{time.time()-t:.0f}s', flush=True)
    print('DONE', save(), f'{time.time()-t:.0f}s')
