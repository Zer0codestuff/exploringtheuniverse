"""Does TESS confirm the Gaia eclipse period? For every star of out/tilt_low.csv: depth of the light curve folded at the Gaia period against folds at 200 random periods.
usage: pincheck.py nthreads -> out/pincheck.csv"""
import sys; sys.path.insert(0, 'programs/planets/src'); import etv, numpy as np, pandas as pd, os; from scipy.ndimage import median_filter; from concurrent.futures import ThreadPoolExecutor
c = pd.read_csv('programs/planets/out/tilt_low.csv'); F = 'programs/planets/out/pincheck.csv'
def stat(t, f, P):
    """variance of the phase-binned curve relative to total, best of a small period range"""
    T = np.ptp(t); b = 0
    for p in P * (1 + np.linspace(-1, 1, 81) * min(.1 * P / T * 4, .002)):
        k = ((t / p) % 1 * 60).astype(int); n = np.bincount(k, minlength=60); m = np.bincount(k, f, minlength=60) / np.maximum(n, 1); b = max(b, (n * m ** 2).sum() / (f ** 2).sum())
    return b
def go(r):
    try:
        d = etv.lcs(int(r.source_id), r.ra, r.dec)
        if len(d) < 300: return dict(sid=r.source_id, nsec=0)
        y = []
        for _, g in d.groupby('sec'):
            g = g.assign(k=np.floor(g.t * 48)).groupby('k').agg(t=('t', 'mean'), f=('f', 'mean')); w = max(int(min(3 * r.pin, 8) * 48) | 1, 49); y.append(np.column_stack([g.t, g.f - median_filter(g.f.values, w, mode='nearest')]))
        y = np.concatenate(y); s = 1.48 * np.median(abs(y[:, 1])); y = y[y[:, 1] < 6 * s]; t, f = y.T; f = f - f.mean(); rng = np.random.default_rng(1); S = {m: stat(t, f, r.pin * m) for m in (1, 2, .5)}; Z = [stat(t, f, r.pin * np.exp(rng.uniform(-.4, .4))) for _ in range(40)]; return dict(sid=r.source_id, nsec=d.sec.nunique(), ntime=np.ptp(t), s1=S[1], s2=S[2], sh=S[.5], z50=np.median(Z), zmax=max(Z), rms=f.std())
    except Exception as e: return dict(sid=r.source_id, err=repr(e)[:80])
if __name__ == '__main__':
    R = []
    with ThreadPoolExecutor(int(sys.argv[1])) as ex:
        for x in ex.map(go, c.itertuples()):
            R.append(x)
            if len(R) % 10 == 0: pd.DataFrame(R).to_csv(F, index=False); print(len(R), flush=True)
    pd.DataFrame(R).to_csv(F, index=False)
