"""Timing-only three-body fit of TIC 140659978, blind to the astrometry. usage: nbfit.py nstart"""
import sys; sys.path.insert(0, 'programs/planets/src'); from nbody import *; from multiprocessing import Pool; import json
S = 4653000064764423040; a, b = [pd.read_csv(f'programs/planets/out/ecl_{S}_{n}.csv') for n in ('pri', 'sec')]; a, b = a[a.e < 60], b[b.e < 100]
tp, ts = (a.t + a.oc / 86400).values, (b.t + b.oc / 86400).values; ep, es = np.hypot(a.e.values, 25) / 86400, np.hypot(b.e.values, 35) / 86400; M1, M2 = .95, .7; P0 = 9.440098; T0 = tp[50]
def res(q, i3=90., dO=0.):
    if not (0 < q[0] < 1 and np.hypot(q[2], q[3]) < .9 and 100 < q[1] < 6000): return np.full(len(tp) + len(ts), 50.)
    x, y = model([*q[:7], P0 + q[7] / 1e5, T0 + q[8] / 1e3], M1, M2, tp, ts, i3, dO); return np.r_[x / ep, y / es]
def two():
    n = np.round((tp - T0) / P0); m = np.round((ts - ts[50]) / P0)
    f = lambda t, n, e: (lambda X: ((t / e - X @ np.linalg.lstsq(X, t / e, rcond=None)[0]) ** 2).sum())(np.column_stack([np.ones(len(t)), n]) / e[:, None]); return f(tp, n, ep) + f(ts, m, es)
def go(k):
    r = np.random.default_rng(k); e, w = r.uniform(.05, .75), r.uniform(0, 2 * np.pi); P3 = np.exp(r.uniform(np.log(300), np.log(3000))) if k % 2 else r.uniform(850, 1100); q = [.02, P3, e * np.cos(w), e * np.sin(w), TREF + r.uniform(0, P3), -.041, 0., 0., 0.]
    try: f = least_squares(res, q, x_scale=[.01, 20, .1, .1, 40, .001, .02, 1, 1], max_nfev=150)
    except Exception: return None
    return f.cost * 2, f.x.tolist()
if __name__ == '__main__':
    print('N', len(tp), len(ts), 'chi2 constant periods', two(), flush=True)
    with Pool(2) as p: R = sorted([x for x in p.map(go, range(int(sys.argv[1]))) if x])
    json.dump(R, open('programs/planets/out/nbfit.json', 'w'))
    for c, q in R[:12]: print(round(c, 1), 'm3 %.1f MJ P %.1f e %.3f w %.1f tp %.1f ecosw %.4f esinw %.4f' % (q[0] * 1047.6, q[1], np.hypot(q[2], q[3]), np.degrees(np.arctan2(q[3], q[2])) % 360, q[4], q[5], q[6]))
