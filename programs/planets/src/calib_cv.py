"""Held-out test of calibration variants per magnitude class. usage: calib_cv.py transits.parquet gmin gmax"""
import os; os.environ['OMP_NUM_THREADS'] = '3'
import sys; sys.path.insert(0, 'programs/planets/src'); import calib
from calib import *
import time
tr = pd.read_parquet(sys.argv[1]); cat = pd.read_parquet(O + 'cat.parquet'); g0, g1 = float(sys.argv[2]), float(sys.argv[3]); cmin = 2.0
S = load_stars(tr, cat, cmin, 5.0, g0, g1); rng = np.random.default_rng(1); p = rng.permutation(len(S)); print(g0, g1, 'stars', len(S), flush=True)
S = [S[i] for i in p[:1500]]; A, B = S[::2], S[1::2]
B1 = lambda b, C: np.ones((len(b), 1))
def B2(b, C): x = np.full(len(b), C - 3.); return np.column_stack([np.ones(len(b)), x])
def B3(b, C): x = np.full(len(b), C - 3.); return np.column_stack([np.ones(len(b)), x, x * x])
B6 = calib.basis
def score(te, c, K):
    o = []
    for s in te:
        b = s['b']; Z, _, _ = zmat(b, s['C'], K); q = b.copy(); q['w'] = b.w.values - (Z @ c if c is not None else 0); e = np.hypot(b.s.values, .03)
        y = q.w.values - nlcorr(b, geom(b, s['ra'], s['dec']), *s['p5'], s['rv']) if 'p5' in s else q.w.values
        r = solve(base(b, 2), y, e)[2]; o.append(1.4826 * np.median(np.abs(r)))
    return np.array(o)
for s in S:
    b = s['b']; p_ = solve(base(b, 1), b.w.values, np.hypot(b.s.values, .1))[0]; s['p5'] = p_[2:5]
s0 = score(A + B, None, knots())
print('before  %s' % np.round(1e3 * np.percentile(s0, [10, 25, 50, 75]), 1), 'formal %.1f' % (1e3 * np.median([s['b'].s.median() for s in S])))
for nm, f, dt in (('const', B1, .1), ('lin', B2, .1), ('quad', B3, .1), ('full6', B6, .1), ('full6 .05', B6, .05), ('full6 .2', B6, .2)):
    calib.basis = f; K = knots(dt=dt); t = time.time(); r = []
    for a, te in ((A, B), (B, A)): c, H, _ = solve_calib(a, K, verbose=False, iters=4); r.append(score(te, c, K))
    r = np.concatenate(r); print(f'{nm:10s}', np.round(1e3 * np.percentile(r, [10, 25, 50, 75]), 1), 'improved %.2f' % (r < s0).mean(), f'{time.time()-t:.0f}s', flush=True)
