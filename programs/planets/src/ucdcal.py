"""Ultracool telescope/colour calibration in 5 folds -> out/calib_ucd.npz, with held-out test"""
from ucdbase import *
def go(f):
    t = pd.read_parquet(TR); g = cat(); S = load_stars(t, g, 1, 6, 4 if SMP == 'fgk' else 12, 21.5, nmin=25, maxjit=.15 if SMP == 'fgk' else 5.); S = [s for s in S if fold(s['sid']) != f][:1400]; c, H, tot = solve_calib(S, KU, order=2, floor=FL, lam=(.15, .06), verbose=False, iters=5); print(f, len(S), 'scatter/noise', np.median(tot).round(3), flush=True); return f, c
def test(a):
    s, b, r = a; o = [s, r.G]
    for cal in (False, True):
        try: x = ustar(s, b, r, cal=cal); o += [*stats(x), len(b)]
        except Exception: o += [np.nan] * 4
    return o
if __name__ == '__main__':
    with Pool(int(os.environ.get('NP', 5))) as p: R = dict(p.map(go, range(5), chunksize=1))
    np.savez(CF, **{f'c{k}': v for k, v in R.items()}); CALU = {k: v for k, v in np.load(CF).items()}; t = pd.read_parquet(TR); g = cat(); J = [(s, b, g.loc[s]) for s, b in t.groupby('sid') if s in g.index and len(b) > 25]
    import ucdbase; ucdbase.CALU = CALU
    with Pool(int(os.environ.get('NP', 5))) as p: Q = pd.DataFrame(p.map(test, J, chunksize=8), columns='sid G r0 e0 c0 n0 r1 e1 c1 n1'.split())
    Q.to_parquet(O + SMP + 'cal_test.parquet'); Q['b'] = pd.cut(Q.G, [4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 18, 19, 20, 21.5]); print(Q.groupby('b', observed=True).agg(n=('G', 'size'), sigma=('e0', 'median'), scatter_raw=('r0', 'median'), scatter_cal=('r1', 'median'), chi_raw=('c0', 'median'), chi_cal=('c1', 'median')).round(3))
