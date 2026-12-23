"""Published orbits against DR4 epoch velocities, rules of LOG.md (Goal A). -> data/planets/orb/rvtest.parquet (per star: A, B so that ln L(lam) = logcosh(lam B) - lam^2 A / 2; scale, drift) and rvnull.npy    usage: orbtest.py fit"""
import sys, glob; import numpy as np, pandas as pd; D = 'data/planets/orb/'; NS = 200
def kep(M, e):
    E = M + e * np.sin(M)
    for _ in range(80): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
def one(v, e, t, r, rng):
    e = np.hypot(e, .1); med = np.median(v); g = np.abs(v - med) < 5 * np.maximum(e, 1.4826 * np.median(np.abs(v - med))); v, e, t = v[g], e[g], t[g]; n = len(v)
    if n < 6: return None
    u = 1 / e ** 2; ph = np.r_[0, rng.uniform(.05, .95, NS)][:, None]; ec = min(r.eccentricity, .995); nu = kep(2 * np.pi * (((t[None] - r.t_periastron) / r.period + ph) % 1), ec); om = np.radians(r.arg_periastron); m = np.cos(nu + om) + ec * np.cos(om); w = u.sum(); v = v - (u * v).sum() / w; m = (m - (m * u).sum(1, keepdims=True) / w) * r.K
    A = (m * m * u).sum(1); B = (m * u * v).sum(1); c0 = (u * v * v).sum(); f = np.maximum((c0 - B ** 2 / np.maximum(A, 1e-12)) / (n - 2), 1.); x = (t - t.mean()) / 365.25; X = np.column_stack([np.ones(n), x, x * x]) / e[:, None]; q, _ = np.linalg.qr(X); d2 = ((q.T @ (v / e)) ** 2).sum() - 0.; k0 = B[0] / A[0] if A[0] > 0 else 0.; z = (v - k0 * m[0]) / e; d3 = ((q.T @ z) ** 2).sum()
    return n, A / f, B / f, f[0], c0 / (n - 1), d2, d3
if __name__ == '__main__':
    a = pd.read_parquet(D + 'tab.parquet'); d = pd.concat([pd.read_parquet(f) for f in glob.glob(D + 'epochrv/*.parquet')]); d = d[d.rv_validity_flag.astype(bool) & ~d.rv_assumed_sb2.fillna(False).astype(bool) & np.isfinite(d.radial_velocity + d.radial_velocity_error)]; d['t'] = d.obs_time_rv + d.obs_time_bary_corr.fillna(0) / 86400e9 - 2739.375; d = d.sort_values('source_id'); s = d.source_id.values; i = np.flatnonzero(np.r_[True, s[1:] != s[:-1], True]); V, E, T = d.radial_velocity.values.astype(float), d.radial_velocity_error.values.astype(float), d.t.values; R, N = [], []; rng = np.random.default_rng(3); a = a.loc[a.index.isin(s)]; pos = {k: j for j, k in enumerate(a.index)}; rows = list(a[['eccentricity', 't_periastron', 'period', 'arg_periastron', 'K']].itertuples(index=False)); print('stars', len(i) - 1, flush=True)
    for j in range(len(i) - 1):
        k = slice(i[j], i[j + 1]); p = pos.get(s[i[j]])
        if p is None: continue
        o = one(V[k], E[k], T[k], rows[p], rng)
        if o is None: continue
        n, A, B, f, c0, d2, d3 = o; R.append((s[i[j]], n, A[0], B[0], f, c0, d2, d3)); N.append(np.column_stack([A[1:], B[1:]]).astype('f4'))
        if j % 10000 == 9999: print(j + 1, flush=True)
    R = pd.DataFrame(R, columns='source_id nv A B f chi0 drift drift_res'.split()).set_index('source_id'); R.to_parquet(D + 'rvtest.parquet'); np.save(D + 'rvnull.npy', np.array(N)); print('TEST DONE', len(R))
