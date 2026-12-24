"""Epoch velocities against the velocity curve that the positions predict for a dark companion. Scale R = measured / predicted amplitude (sign of the orbit free: positions do not know which node approaches); robust likelihood with a free share of false values. usage: hvrv.py <id> [...]"""
import sys; sys.path[:0] = ['.', 'programs/planets/src', 'programs/dynamics']; import numpy as np, pandas as pd; from scipy.optimize import minimize; L = pd.read_csv('programs/planets/out/win_hx.csv').set_index('source_id')
def curve(r, t):                                                   # km/s of the photocentre along the line of sight, up to sign: -(a sin i / plx) with node angles from Thiele-Innes C, H
    A, B, F, G = r.TA, r.TB, r.TF, r.TG; w1, w2 = np.arctan2(B - F, A + G), np.arctan2(-B - F, A - G); w = (w1 + w2) / 2; i = np.radians(r.inclination); a = r.semi_major_axis / r.parallax; M = 2 * np.pi * (t * 365.25 / r.period - r.ph); M = np.mod(M, 2 * np.pi); E = M + r.eccentricity * np.sin(M)
    for _ in range(80): E -= (E - r.eccentricity * np.sin(E) - M) / (1 - r.eccentricity * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + r.eccentricity) * np.sin(E / 2), np.sqrt(1 - r.eccentricity) * np.cos(E / 2)); K = 29.7847 * a * abs(np.sin(i)) / (r.period / 365.25) / np.sqrt(1 - r.eccentricity ** 2); return K * (np.cos(nu + w) + r.eccentricity * np.cos(w)), K
def rv(s): d = pd.read_parquet(f'data/cache/epoch/EPOCH_PARAMETERS_RVS_SINGLE/{s}.parquet'); d = d[d.radial_velocity.notna() & (d.radial_velocity_error > 0)]; return (d.obs_time_rv.astype(float).values + d.obs_time_bary_corr.astype(float).values / 86400e9) / 365.25 - 7.5, d.radial_velocity.astype(float).values, d.radial_velocity_error.astype(float).values
def nll(p, v, e, c, R):
    g, lj, x = p; s2 = e ** 2 + np.exp(2 * lj); q = 1 / (1 + np.exp(-x)); return -np.log((1 - q) * np.exp(-(v - g - R * c) ** 2 / 2 / s2) / np.sqrt(2 * np.pi * s2) + q / 800).sum()
def prof(v, e, c, Rs):
    o = [];
    for R in Rs:
        b = min((minimize(nll, [g0, l0, -1.5], args=(v, e, c, R), method='Nelder-Mead', options=dict(maxiter=900)) for g0 in (np.median(v - R * c), np.average(v - R * c, weights=1 / e ** 2)) for l0 in (.5,)), key=lambda z: z.fun); o.append((b.fun, *b.x))
    return np.array(o)
if __name__ == '__main__':
    for s in map(int, sys.argv[1:]):
        r = L.loc[s]; t, v, e = rv(s); c, K = curve(r, t); Rs = np.arange(-3, 3.01, .1); o = prof(v, e, c, Rs); n = o[:, 0]; j = n.argmin(); k = n < n.min() + .5; k2 = n < n.min() + 2; z = n[abs(Rs) < .01][0]
        print(f"\n{s} G {r.G:.2f} n {len(v)} median error {np.median(e):.1f} K dark {K:.1f} km/s, predicted range at the epochs {np.ptp(c):.1f} | best R {Rs[j]:.1f} (68%: {Rs[k].min():.1f} to {Rs[k].max():.1f}; 95%: {Rs[k2].min():.1f} to {Rs[k2].max():.1f}), ln L gain over no motion {z - n.min():.1f}; at R = +1 {z - n[abs(Rs - 1) < .01][0]:.1f}, -1 {z - n[abs(Rs + 1) < .01][0]:.1f}; systemic {o[j, 1]:.1f}, extra {np.exp(o[j, 2]):.1f}, false {1 / (1 + np.exp(-o[j, 3])):.2f}")
        if len(sys.argv) == 2: i = np.argsort(t); print('  '.join('%.2f:%.0f+-%.0f(%.0f)' % x for x in zip(t[i], v[i], e[i], c[i])))
