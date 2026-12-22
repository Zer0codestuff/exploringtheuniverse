"""Inject inner companions into real scanning sequences of quality wide-binary members and run the same veto statistics.
The epochs of each host supply times, scan angles, parallax factors and errors; noise is Gaussian at the empirical R of quiet stars of that magnitude.
Output data/dynamics/epinj.parquet: host, pair geometry, companion (lp = log10 P/day, q, a), statistics, pm bias [mas/yr]. Rows with q = 0 are null trials.
CLI: epinj.py floor | epinj.py run NSTAR NSIM NPROC"""
import os, sys, time, numpy as np, pandas as pd
import epveto as V, mlr
from numba import njit
from types import SimpleNamespace
D = V.D
MG = np.linspace(1, 16, 600); MM = mlr.mass(MG); LF = lambda m: 10 ** (-.4 * np.interp(-np.asarray(m), -MM, MG))      # G-band light from the calibrated mass-luminosity relation


@njit(cache=True)
def xy(P, e, w, O, ci, ph, a, t):
    n, m = len(P), len(t); X = np.empty((n, m)); Y = np.empty((n, m))
    for i in range(n):
        k = np.sqrt(1 - e[i] ** 2); c, s, cO, sO = np.cos(w[i]), np.sin(w[i]), np.cos(O[i]), np.sin(O[i])
        for j in range(m):
            M = (2 * np.pi * (t[j] / P[i] + ph[i])) % (2 * np.pi); E = M + .85 * e[i] * np.sign(np.sin(M))
            for _ in range(60):
                d = (E - e[i] * np.sin(E) - M) / (1 - e[i] * np.cos(E)); E -= d
                if abs(d) < 1e-8: break
            p = np.cos(E) - e[i]; q = k * np.sin(E); u = c * p - s * q; v = (s * p + c * q) * ci[i]; X[i, j] = a[i] * (cO * u - sO * v); Y[i, j] = a[i] * (sO * u + cO * v)
    return X, Y


def draw(rng, n, m, s, dist, logP=(5.03, 2.28), qmin=.05):
    """Companions to a photometric mass m; keep the total light. Only those inside s/5 and closer than 1 arcsec."""
    q = rng.uniform(qmin, 1, n); lp = rng.normal(*logP, n); mp = np.full(n, float(m))
    for _ in range(4): f = LF(q * mp) / LF(mp); mp = np.interp(-(LF(m) / (1 + f)), -LF(MM), MM)
    f = LF(q * mp) / LF(mp); f = np.where(q * mp < MM.min(), 0, f); P = 10 ** (lp - 2.5626); a = (mp * (1 + q) * P ** 2) ** (1 / 3); e = np.where(P < .03, 0, rng.uniform(0, .95, n)); ok = (a < s / 5) & (a / dist < 1) & (P > 3e-3)
    return pd.DataFrame(dict(q=q, lp=lp, mt=mp * (1 + q), f=f, P=P, a=a, e=e, aph=a * np.abs(q / (1 + q) - f / (1 + f)), ok=ok))


def one(a):
    r, nsim, Rq = a; z = V.Star(int(r.sid), r.G); rng = np.random.default_rng(int(r.sid) % 2 ** 32)
    if z.n < 20: return None
    d = draw(rng, nsim * 6, r.m, r.s, 1000 / r.plx); frac = d.ok.mean(); d = d[d.ok].head(nsim).reset_index(drop=True); n = len(d); nn = nsim // 5
    X, Y = xy(d.P.values, d.e.values, *(rng.uniform(0, 2 * np.pi, n) for _ in range(2)), rng.uniform(-1, 1, n), rng.uniform(0, 1, n), d.aph.values * r.plx, z.t)
    S = np.r_[z.s * X + z.c * Y, np.zeros((nn, z.n))]; T0 = z.stats(S)[4]; rq = rng.choice(Rq, n + nn); w = S + rng.standard_normal(S.shape) * z.e * rq[:, None]; T = z.stats(w)
    d = pd.concat([d, pd.DataFrame(dict(q=np.zeros(nn), lp=np.nan, mt=r.m, f=0., P=np.nan, a=0., e=0., aph=0., ok=True))], ignore_index=True)
    return d.assign(sid=r.sid, pid=r.pid, G=r.G, m=r.m, mo=r.mo, s=r.s, plx=r.plx, lg=r.lg, frac=frac, T7=T[0], TO=T[1], R=T[2], ruwe=T[2] / rq, dpa=T0[:, 0], dpd=T0[:, 1]).drop(columns="ok").astype({k: np.float32 for k in ("q", "lp", "mt", "f", "P", "a", "e", "aph", "T7", "TO", "R", "ruwe", "dpa", "dpd")})


if __name__ == "__main__":
    st = pd.read_parquet(D + "epstats.parquet"); st = st[(st.n >= 20) & np.isfinite(st.G)]
    if sys.argv[1] == "floor":
        g = np.r_[6, np.arange(8.5, 16.1, .5)]; j = []; c = []
        for lo in g:
            k = st[np.abs(st.G - lo) < (.5 if lo > 8 else 2)]; c.append(np.median(k.R ** 2 * k.s ** 2) if len(k) > 15 else np.nan)
        old = V.floor(st.G); sc = np.sqrt(np.maximum(st.s ** 2 - old ** 2, 0)); cc = [np.median(sc[np.abs(st.G - lo) < (.5 if lo > 8 else 2)]) for lo in g]; j = np.sqrt(np.maximum(np.array(c) - np.array(cc) ** 2, .01 ** 2)); k = np.isfinite(j); np.savez(V.FLOOR, G=g[k], j=j[k]); print(np.c_[g, j, cc].round(3))
    else:
        from concurrent.futures import ProcessPoolExecutor
        t = time.time(); N, ns, npr = map(int, sys.argv[2:5]); c = pd.read_parquet(D + "wb_cat.parquet"); h = pd.concat([c.assign(sid=c[f"source_id{i}"], G=c[f"phot_g_mean_mag{i}"], m=c[f"M{i}"], mo=c[f"M{3-i}"])[["sid", "pid", "G", "m", "mo", "s", "plx", "lg"]] for i in (1, 2)]); h = h[h.sid.isin(st.source_id)].drop_duplicates("sid"); h['bin'] = np.digitize(h.lg, [-10, -9.5, -9, -8]); h = pd.concat([x.sample(min(N // 5, len(x)), random_state=3) for _, x in h.groupby('bin')])
        q = st[(st.T7 < 6) & (st.TO < 20) & (st.R < 2)]; Q = {int(g): q.R[np.abs(q.G - g) < .75].values for g in range(5, 17)}; nn = [int(np.clip(round(g), 5, 16)) for g in h.G]
        with ProcessPoolExecutor(npr) as ex: L = [x for x in ex.map(one, [(r, ns, Q[g] if len(Q[g]) > 10 else q.R.values) for r, g in zip([SimpleNamespace(**x) for x in h.to_dict('records')], nn)], chunksize=8) if x is not None]
        d = pd.concat(L, ignore_index=True); d.to_parquet(D + "epinj.parquet"); print(len(L), "hosts", len(d), "trials %.0fs" % (time.time() - t))
