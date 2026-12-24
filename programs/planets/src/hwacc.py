"""Orbit of 312030271703261440 with extra terms: (a) constant acceleration, (b) scan-angle signal of a fixed second point with 7% of the light (delta(D) from fits of one star to a blend with the measured Gaia line spread), (c) relative motion to the wide white dwarf with the period left free. Visits resampled. -> out/hwacc.txt"""
import sys, numpy as np, pandas as pd; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import light as L; from scipy.optimize import least_squares
B_ = 'data/planets/hwd/epochs.parquet'; import os
if not os.path.exists(B_): L.epochs('Golden_sample/EpochAstrometryGoldenSample/data/region=020/sector_001/EpochAstrometryGoldenSample_020_001_011.parquet').to_parquet(B_)
b = pd.read_parquet(B_); out = open('programs/planets/out/hwacc.txt', 'w'); rng = np.random.default_rng(1)
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
def X(b, P, e, ph, ex): 
    s, c, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values; X0 = L.design(b, P, e, ph)
    return np.column_stack([X0] + ([s * t ** 2 / 2, c * t ** 2 / 2] if ex else []))
def fit(b, w, j, ex=0, p0=(2069., .5, None), y=None, free=(300., 8000.)):
    y = b.w.values if y is None else y; W = np.sqrt(w) / np.hypot(b.s.values, j)
    def lin(p): A = X(b, np.exp(p[0]), p[1], p[2], ex); q = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)[0]; return q, y - A @ q
    r = least_squares(lambda p: lin(p)[1] * W, [np.log(p0[0]), p0[1], p0[2]], bounds=([np.log(free[0]), 0, p0[2] - 1], [np.log(free[1]), .97, p0[2] + 1]), loss='soft_l1', f_scale=3., x_scale=[.01, .05, .05]); q, res = lin(r.x); return dict(P=np.exp(r.x[0]), e=r.x[1], ph=r.x[2], q=q, res=res, chi=2 * r.cost)
f = min((fit(b, 1., .1, 0, (2000., .45, p)) for p in (0, .1, .25, .5, .75)), key=lambda z: z['chi']); k = abs(f['res']) < 6 * max(1.4826 * np.median(abs(f['res'])), .05); b = b[k].reset_index(drop=True); f = fit(b, 1., .1, 0, (f['P'], f['e'], f['ph'])); j = next(x for x in np.arange(0, 2, .005) if np.mean((f['res'] / np.hypot(b.s, x)) ** 2) < 1); f = fit(b, 1., j, 0, (f['P'], f['e'], f['ph'])); g = np.r_[0, np.cumsum(np.diff(b.t) * 365.25 > 1)]; nv = g.max() + 1
say('transits', len(b), 'visits', nv, 'P %.0f e %.3f' % (f['P'], f['e']), 'jitter %.3f mas, residual rms %.3f, median error %.3f, chi2 %.1f' % (j, f['res'].std(), b.s.median(), f['chi'])); np.savez('data/planets/hwd/orbit.npz', P=f['P'], e=f['e'], ph=f['ph'], j=j)
a = fit(b, 1., j, 1, (f['P'], f['e'], f['ph'])); say('with acceleration: P %.0f e %.3f, acceleration ra %.3f dec %.3f mas/yr2, chi2 %.1f' % (a['P'], a['e'], *a['q'][-2:], a['chi']))
BS = []
for _ in range(400):
    w = np.bincount(rng.integers(0, nv, nv), minlength=nv)[g] + 1e-9
    try: x, y = fit(b, w, j, 0, (f['P'], f['e'], f['ph'])), fit(b, w, j, 1, (a['P'], a['e'], a['ph']))
    except Exception: continue
    BS.append(np.r_[x['P'], x['e'], x['q'][2:5], y['P'], y['e'], y['q'][-2:], y['q'][2:5]])
BS = np.array(BS); np.save('data/planets/hwd/bs.npy', BS); say(len(BS), 'resamplings; P free: %.0f +- %.0f, pm %.3f +- %.3f, %.3f +- %.3f' % (np.median(BS[:, 0]), BS[:, 0].std(), f['q'][2], BS[:, 2].std(), f['q'][3], BS[:, 3].std())); say('acceleration errors ra %.3f dec %.3f, 95%% upper limit of the size %.3f mas/yr2; P then %.0f +- %.0f' % (BS[:, 7].std(), BS[:, 8].std(), np.quantile(np.hypot(BS[:, 7], BS[:, 8]), .95), np.median(BS[:, 5]), BS[:, 5].std()))
# relative motion
pw, ew, cw = np.array([49.6365, .6274]), np.array([.0416, .0496]), .2354; pl = 6.0623; PMO = L.POS[0, 2:]; off = f['q'][2:4]
say('own fit gives the proper motion relative to the archive track: %.3f %.3f' % tuple(off))
np.savez('data/planets/hwd/pm.npz', bs=BS[:, 2:4], f=off)
