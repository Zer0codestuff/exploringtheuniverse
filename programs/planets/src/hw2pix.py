"""Fourth-star test of 1655320150095987968 by the image shape only (method of programs/lensing/hwd_pix.py and qsoimg.py; 12-sample windows, own line-spread functions). A hot star that gives 4 to 6% of the G light at a fixed place 40 to 600 mas away?
Statistic: chi2(two points, share f) - chi2(one point), smallest over direction; compared with reference stars, plain and with the same point injected. Half of the references build the line-spread functions, the other half is the test."""
import sys, os; sys.path[:0] = ['.', 'programs/lensing']; import numpy as np, pandas as pd, multiprocessing as mp, qsoimg as Q; Q.D = 'data/planets/hwd/q2_'; HOST = 1655320150095987968; RHO = (40, 50, 60, 75, 90, 105, 120, 150, 200, 250, 300, 400, 500); PA = np.arange(0, 2 * np.pi, np.pi / 8); FS = (.04, .06)
def dchi(s, rho, f): return np.array([s.solve(('p', rho * np.sin(a), rho * np.cos(a), f, s.th), s.x0, 2)[1].sum() - s.c1.sum() for a in PA]) / s.sc
def inject(dat, s, rho, a, f): two = s.shape(('p', rho * np.sin(a), rho * np.cos(a), f, s.th), s.x0)[0]; one = s.shape(None, s.x0)[0]; return np.maximum(dat[0] + s.F[s.tr][:, None] * (two - one), 1.), dat[1], dat[2]
def job(i):
    try:
        dat = Q.read(i); T = np.load(Q.D + 'lsf.npz')['T']; s = Q.Src(dat, T); s.solve(None, s.x0, 3); o = {}; rg = np.random.default_rng(i % 2 ** 31)
        for f in FS:
            for r in RHO: o[f, r] = dchi(s, r, f); a = rg.uniform(0, 6.28); o[f, r, 'inj'] = dchi(Q.Src(inject(dat, s, r, a, f), T), r, f)
        return i, s.sc, len(dat[0]), s.nt, o
    except Exception as e: print(i, repr(e)[:120], flush=True)
if __name__ == '__main__':
    out = open('programs/planets/out/hw2pix.txt', 'w')
    def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
    ex = lambda s: os.path.exists(f'data/cache/epoch/EPOCH_IMAGE/{s}.parquet') and os.path.getsize(f'data/cache/epoch/EPOCH_IMAGE/{s}.parquet') > 5000; ids = [s for s in pd.read_csv('data/planets/hwd/ref2.csv').source_id if ex(s)]; A, B = ids[::2], ids[1::2]; Q.lsf(A, 6)
    with mp.Pool(3) as p: R = [r for r in p.map(job, [HOST] + B, chunksize=2) if r]
    pd.to_pickle(R, 'data/planets/hwd/pix2.pkl'); h = R[0]; assert h[0] == HOST; say('host: reduced chi2 %.2f, %d windows, %d transits; %d test stars, median reduced chi2 %.2f' % (h[1], h[2], h[3], len(R) - 1, np.median([r[1] for r in R[1:]])))
    for f in FS:
        for r in RHO: m = h[4][f, r].min(); a = np.array([x[4][f, r].min() for x in R[1:]]); j = np.array([x[4][f, r, 'inj'].min() for x in R[1:]]); say('share %.2f rho %3d mas (%.0f au): host %.1f | single stars median %.1f, 2.5%% %.1f | with the point median %.1f, 97.5%% %.1f; share of injected stars that look as single as the host %.3f' % (f, r, r / 2.392, m, np.median(a), np.percentile(a, 2.5), np.median(j), np.percentile(j, 97.5), (j >= m).mean()))
