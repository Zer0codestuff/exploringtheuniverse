"""heavyvet.py id ...   quick vetting of a star that passes the heavy rule: G, BP, RP light curves binned in time, slopes of BP and RP on the G lens model (a lens is grey: all 1), smooth alternatives, lens against orbit in positions. Figure data/lensing/plots/heavy_<id>.png"""
import os, sys, numpy as np, pandas as pd; R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
import ground_auto as GA, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; from gdr4 import epochs; from scipy.optimize import least_squares
def u(q, t, E, N): x = (t - q[0]) / np.exp(q[1]); S, C = np.sin(q[3]), np.cos(q[3]); return x * S + q[2] * C - q[4] * E, x * C - q[2] * S - q[4] * N
def mag(q, t, E, N): x, y = u(q, t, E, N); z = x * x + y * y; return 2500 * np.log10((z + 2) / np.sqrt(z * (z + 4)))
for s in map(int, sys.argv[1:]):
    a, g, h, ra, de = GA.export(s); p = epochs.load_phot(s); y = 1e3 * (g.mag.median() - g.mag.values); e = 1e3 * g.err.values; t, E, N = g.t.values, g.pE.values, g.pN.values; best = None
    for k in (1, 1.8):
        for sg in (1, -1):
            for f in np.arange(0, 6.2, .785):
                r = least_squares(lambda q: (lambda v: (v - np.average(v, weights=e ** -2)) / e)(y - mag(q, t, E, N)), [h.p_t0, np.log(k * h.p_tE), sg * abs(h.p_u0), f, max(h.p_piE, .02)], x_scale=[.02, .1, .1, .3, .05], loss="soft_l1", max_nfev=80)
                if best is None or r.cost < best.cost: best = r
    q = best.x; m = mag(q, t, E, N); off = np.average(y - m, weights=e ** -2); print(f"\n{s} ra {ra:.4f} de {de:.4f} G {g.mag.median():.2f} light-curve-only lens: t0 {2017.5+q[0]:.2f} tE {365.25*np.exp(q[1]):.0f} d u0 {q[2]:.2f} piE {q[4]:.3f} peak {np.ptp(m):.1f} mmag; chi2 {(((y-m-off)/e)**2).sum():.0f} of {len(y)}")
    for d in (1, 2, 3, 5): P = np.vander(t / 3, d + 1) / e[:, None]; print(f"   polynomial {d}: {((y/e - P@np.linalg.lstsq(P, y/e, rcond=None)[0])**2).sum():.0f}", end="")
    fr = np.linspace(.15, 4, 800); c = []
    for f in fr: P = np.column_stack([np.ones(len(t)), np.sin(6.2832 * f * t), np.cos(6.2832 * f * t)]) / e[:, None]; c.append(((y / e - P @ np.linalg.lstsq(P, y / e, rcond=None)[0]) ** 2).sum())
    print(f"   sine P {1/fr[np.argmin(c)]:.2f} yr: {min(c):.0f}"); T = p.t.values.astype(float); n = len(T); gi = np.interp(T, t, m); Y = {"BP": p.bp.values.astype(float), "RP": p.rp.values.astype(float), "G": p.m.values.astype(float)}; F, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
    for x, (b, v) in zip(ax, Y.items()):
        k = np.isfinite(v); v = -1e3 * (v - np.nanmedian(v)); sc = 1.4826 * np.nanmedian(np.abs(v[k] - np.median(v[k]))); k &= np.abs(v) < 6 * sc; A = np.column_stack([gi[k], np.ones(k.sum())]); c = np.linalg.lstsq(A, v[k], rcond=None)[0]; r = v[k] - A @ c; err = r.std() * np.sqrt(np.linalg.inv(A.T @ A)[0, 0]); print(f"   {b}: amplitude {c[0]:.2f} +- {err:.2f} of the G lens, scatter {r.std():.1f} mmag, n {k.sum()}"); x.plot(T[k] + 2017.5, v[k] - c[1], ".", ms=4); tt = np.linspace(t.min(), t.max(), 500); x.plot(t[np.argsort(t)] + 2017.5, m[np.argsort(t)], "k-", lw=.8); x.set_ylabel(b)
    plt.savefig(f"data/lensing/plots/heavy_{s}.png", dpi=80); plt.close()
