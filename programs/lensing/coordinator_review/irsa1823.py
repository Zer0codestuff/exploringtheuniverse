"""Coordinator check: ZTF light curve of Gaia DR4 1823388856154896768 straight from IRSA (not SNAD) against the lens fitted to Gaia only in the node, and neighbours as controls."""
import sys, io, requests, numpy as np, pandas as pd; sys.path.insert(0, 'nodes/position-led-microlensing-dr4')
import verify as V; from scipy.optimize import least_squares
def ztf(ra, dec, r=1.5):
    u = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE%20{ra}%20{dec}%20{r/3600:.6f}&BAD_CATFLAGS_MASK=32768&FORMAT=csv"; x = requests.get(u, timeout=1500); x.raise_for_status(); return pd.read_csv(io.StringIO(x.text))
s = 1823388856154896768; ra, dec = V.POS[s]; d = ztf(ra, dec); print(d.groupby(['oid', 'filtercode']).agg(n=('mag', 'size'), first=('hjd', 'min'), last=('hjd', 'max'), med=('mag', 'median')).to_string())
a, g = V.a_[V.a_.source_id == s], V.g_[V.g_.source_id == s]; t = a.t.values; S, C = np.sin(a.scan_angle.values), np.cos(a.scan_angle.values); X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]); e = a.sigma.values; G = 1e3 * (g.mag.median() - g.mag.values); eg = np.hypot(1e3 * g.err.values, 3)
def mod(q, t, E, N): return V.mag(q, t, E, N)
def f(q):   # Gaia only: positions and G, free baseline
    x, y = V.u(q, t, a.pE.values, a.pN.values); X = np.column_stack([X5, (S * x + C * y) / (x * x + y * y + 2)]) / e[:, None]; r = a.w.values / e; r = r - X @ np.linalg.lstsq(X, r, rcond=None)[0]; m = G - mod(q, g.t.values, g.pE.values, g.pN.values); return np.r_[r, np.clip((m - np.median(m)) / eg, -20, 20)]
q0 = V.START[s]; best = min((least_squares(f, [q0[0], np.log(q0[1]), sg * q0[2], q0[3] * np.sin(h), q0[3] * np.cos(h)], x_scale=[.02, .1, .1, .1, .1], max_nfev=200) for sg in (1, -1) for h in np.arange(0, 6.2, .6)), key=lambda r: r.cost); q = best.x; print('Gaia-only fit', q.round(3), 'chi2', 2 * best.cost, 'for', len(best.fun))
for o, z in d.groupby('oid'):
    if len(z) < 40: continue
    tt = (z.hjd.values - 2457936.875) / 365.25; m = mod(q, tt, *V.sun(tt, ra, dec)); y = -1000 * z.mag.values; A = np.column_stack([m, np.ones(len(m))]); w = 1 / np.hypot(1000 * z.magerr.values, 10); k = np.ones(len(m), bool)
    for _ in range(4): c = np.linalg.lstsq(A[k] * w[k, None], y[k] * w[k], rcond=None)[0]; r = (y - A @ c) * w; k = abs(r) < 5 * 1.48 * np.median(abs(r[k]))
    c0 = ((y[k] * w[k] - np.average(y[k], weights=w[k] ** 2) * w[k]) ** 2).sum(); er = np.sqrt(np.linalg.inv((A[k] * w[k, None]).T @ (A[k] * w[k, None]))[0, 0]); yr = pd.Series(-y / 1000).groupby(np.floor(tt + 2017.5)).median(); print(o, z.filtercode.iloc[0], 'n', k.sum(), 'forecast range %.0f mmag, measured/forecast %.3f +- %.3f, chi2 const %.0f lens %.0f' % (np.ptp(m), c[0], er, c0, (r[k] ** 2).sum()), yr.round(3).to_dict())
