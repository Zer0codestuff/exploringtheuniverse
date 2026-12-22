"""Out-of-fold calibration per magnitude class -> out/calib.npz (coef[class, fold], fold assignment by source_id hash).
usage: folds.py transits.parquet"""
import os; os.environ['OMP_NUM_THREADS'] = '1'
import sys; sys.path.insert(0, 'programs/planets/src'); from calib import *
from multiprocessing import Pool
CLS = [(5.5, 9.6), (9.6, 11.0), (11.0, 13.0), (13.0, 16.2)]; NF = 5; DT = .05
def fold(s): return int((int(s) >> 12) * 2654435761 % 2 ** 32 % NF)
def klass(G):
    for i, (a, b) in enumerate(CLS):
        if a <= G < b: return i
    return None
def go(a):
    k, f, p = a; tr = pd.read_parquet(p); cat = pd.read_parquet(O + 'cat.parquet'); g0, g1 = CLS[k]
    pad = .3 if k in (0, 1) else 0                                  # neighbouring bright classes share calibrators
    S = load_stars(tr, cat, 1.9, 5.0, g0 - pad, g1 + (pad if k == 0 else 0)); rng = np.random.default_rng(0); S = [S[i] for i in rng.permutation(len(S)) if fold(S[i]['sid']) != f][:3000]
    c, H, t = solve_calib(S, knots(dt=DT), verbose=False, iters=5); print(k, f, len(S), flush=True); return k, f, c
if __name__ == '__main__':
    with Pool(5) as P: r = P.map(go, [(k, f, sys.argv[1]) for k in range(len(CLS)) for f in range(NF)], chunksize=1)
    np.savez(O + 'calib.npz', **{f'c{k}_{f}': c for k, f, c in r})
