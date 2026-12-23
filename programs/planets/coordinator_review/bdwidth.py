"""Coordinator check of the dark pair 2MASS J1637+6435: does the raw image get wider when the companion should stand far from the star along the scan?
Own analysis (only the reading of raw windows uses the agent's helper): one Gaussian plus sky per window, width relative to the same strip, row, telescope and gate of quiet stars,
then width squared against separation squared. A companion with light share b adds b(1-b)s^2 to the variance. Calibration of the response by adding a second image to the raw windows."""
import os, sys, pickle, numpy as np, pandas as pd
N = 'nodes/hidden-pair-of-brown-dwarfs'; sys.path.insert(0, N); import light
C = 'data/planets/coord_bd.pkl'; F = pd.read_csv(N + '/data/files.csv')
if not os.path.exists(C):
    D = {}
    for k in range(0, len(F), 12): D.update(light.get(F.source_id.tolist()[k:k + 12], 'image')); print(k, len(D), flush=True)
    pickle.dump(D, open(C, 'wb'))
D = pickle.load(open(C, 'rb')); P = light.P
ORB = {1635111852228375168: (1563.47, .30195, 514.456, -23.1921, 4.45587, 7.03092, 17.6311, 24.2684, 60.015)}
def rel(o, t, th):                                        # along-scan separation companion minus star [mas], t in days from J2017.5, th in rad
    p, e, tp, A, B, Fi, G, a0, sep = o; M = 2 * np.pi * (t - tp) / p; E = M.copy()
    for _ in range(60): E = M + e * np.sin(E)
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); return -sep / a0 * ((B * x + G * y) * np.sin(th) + (A * x + Fi * y) * np.cos(th))
def rows(d, o=None, inj=0.):
    R = []
    for r in d.itertuples():
        na, nc = P(r.n_samp_al).astype(int), P(r.n_samp_ac).astype(int); y, xa, sa, g, bg, th = (P(v) for v in (r.af19_samples, r.sample_pos_al, r.sample_size_al, r.gates, r.background, r.scan_pos_angle))
        if len(na) != 10 or (na * nc)[1:].sum() > len(y) or len(y) % 1: continue
        off = np.r_[0, np.cumsum((na * nc)[1:])]; tid = int(r.transit_id); t = (204800e-9 * ((tid >> 17) & 0x3FFFFFFFFFF) + light.CLOCK) / 86400 - 7.5 * 365.25
        if t < -2.6 * 365.25: continue
        for k in range(1, 10):
            if na[k] < 11: continue
            p = y[off[k - 1]:off[k]].reshape(na[k], nc[k]).sum(1); x = np.arange(na[k]) * abs(sa[k]); T = np.radians(th[k])
            if not np.isfinite(p).all(): continue
            if inj:
                s = float(rel(o, np.array([t]), np.array([T]))[0]); b = np.median(np.r_[p[:2], p[-2:]]); q = p - b; f = np.fft.rfftfreq(len(p) * 8, abs(sa[k])); z = np.zeros(len(p) * 8); z[len(p) * 3:len(p) * 4] = q; p = (1 - inj) * q + inj * np.fft.irfft(np.fft.rfft(z) * np.exp(-2j * np.pi * f * s), len(z))[len(p) * 3:len(p) * 4] + b
            R.append((tid, t, T, (r.ccd_row * 100 + k) * 10 + ((tid >> 15) & 3) * 1000000 + int(g[k]) * 10000000, gauss(x, p)))
    return pd.DataFrame(R, columns=['tid', 't', 'th', 'cfg', 'v'])
def gauss(x, p):                                          # variance of a Gaussian plus constant, weights fixed by the peak
    j = p.argmax()
    if j < 2 or j > len(p) - 3: return np.nan
    c, v, w = x[j], 75. ** 2, 1 / np.maximum(p, p.max() * .02)
    for _ in range(25):
        g = np.exp(-(x - c) ** 2 / 2 / v); X = np.column_stack([g, g * (x - c) / v, g * (x - c) ** 2 / 2 / v ** 2, np.ones(len(x))]); A = (X * w[:, None]).T @ X
        try: q = np.linalg.solve(A, (X * w[:, None]).T @ p)
        except np.linalg.LinAlgError: return np.nan
        c += np.clip(q[1] / q[0], -20, 20); v = np.clip(v + np.clip(q[2] / q[0], -800, 800), 1500, 30000)
    return v
if __name__ == '__main__':
    quiet = [s for s in F[F.role == 'quiet'].source_id if s in D]; Q = pd.concat([rows(D[s]).assign(s=s) for s in quiet]).dropna(); print('quiet stars', len(quiet), 'windows', len(Q), 'median variance %.0f mas2' % Q.v.median())
    def table(X, ref): return X.assign(d=X.v - X.cfg.map(ref))
    def slope(X, o):
        X = X.dropna(); g = X.groupby('tid').agg(d=('d', 'median'), n=('d', 'size'), t=('t', 'first'), th=('th', 'first'), fov=('tid', lambda z: (z.iloc[0] >> 15) & 1)); g = g[g.n > 3]; s = rel(o, g.t.values, g.th.values)
        yr = g.t.values / 365.25; W = np.column_stack([s ** 2, np.ones(len(g)), g.fov, yr, yr ** 2, np.sin(2 * g.th), np.cos(2 * g.th)]); ok = np.ones(len(g), bool)
        for _ in range(5): q = np.linalg.lstsq(W[ok], g.d.values[ok], rcond=None)[0]; r = g.d.values - W @ q; ok = abs(r) < 4 * 1.4826 * np.median(abs(r[ok]))
        e = np.sqrt(np.linalg.inv(W[ok].T @ W[ok])[0, 0] * (r[ok] ** 2).sum() / (ok.sum() - 7)); return q[0], e, ok.sum(), np.abs(s).max(), (s ** 2).std()
    ref = Q.groupby('cfg').v.median()[lambda z: Q.groupby('cfg').v.size() > 8]
    for s, o in ORB.items():
        a = slope(table(rows(D[s]), ref), o); print(s, 'slope %.4f +- %.4f from %d visits, separation up to %.0f mas' % a[:4])
        for f in (.02, .05, .072, .137, .25): b = slope(table(rows(D[s], o, f), ref), o); print('   with %.1f%% light added: slope %.4f (added %.4f, that is %.1f errors)' % (100 * f, b[0], b[0] - a[0], (b[0] - a[0]) / a[1]))
        z = np.array([slope(table(Q[Q.s == q], ref), o)[0] for q in quiet if (Q.s == q).sum() > 150]); print('   same track on %d quiet stars: slope %.4f, scatter %.4f' % (len(z), np.median(z), 1.4826 * np.median(abs(z - np.median(z)))))
