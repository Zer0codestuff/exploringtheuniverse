"""Round 5 goal 1 (a): accelerations and jerks of all stars near the Hyades from raw epochs. hyacc.py fit | inj. Output data/clusters/r5/hyacc.parquet"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import store; from hyget import D
from concurrent.futures import ProcessPoolExecutor
def epochs(d, row):
    j = slice(d["o"][row], d["o"][row + 1]); f = d["q"][j]; k = ((f & 96) == 0) & np.isfinite(d["w"][j]) & np.isfinite(d["s"][j]); t, th, fw, w, se = (np.asarray(d[x][j], float)[k] for x in ("t", "th", "fw", "w", "s")); u = np.argsort(t); return t[u], th[u], fw[u], w[u], np.hypot(se[u], .03)
def design(t, th, fw, n):
    s, c = np.sin(th), np.cos(th); return np.c_[tuple(x for i in range((n - 1) // 2) for x in (s * t ** i / [1, 1, 2, 6][i], c * t ** i / [1, 1, 2, 6][i])) + (fw,)]
def lin(e, n, clip=4.):
    t, th, fw, w, se = e; X = design(t, th, fw, n); k = np.ones(len(t), bool); jit = 0.
    for _ in range(12):
        s = np.hypot(se, jit); W = 1 / s; C = np.linalg.inv((X[k] * W[k, None]).T @ (X[k] * W[k, None])); p = C @ ((X[k] * W[k, None]).T @ (w[k] * W[k])); r = (w - X @ p) * W; c2 = (r[k] ** 2).sum() / max(k.sum() - n, 1)
        if c2 > 1.05: jit = np.sqrt(jit ** 2 + np.median(se) ** 2 * (c2 - 1)) if jit == 0 else jit * c2 ** .5
        k2 = np.abs(r) < clip
        if k2.sum() < n + 6: break
        if (k2 == k).all() and c2 < 1.06: break
        k = k2
    return p, C, jit, k, w - X @ p
def summary(e):
    o = dict(n=len(e[0]), span=np.ptp(e[0]))
    for n in (5, 7, 9):
        p, C, j, k, r = lin(e, n); o.update({f"jit{n}": j, f"plx{n}": p[-1], f"pa{n}": p[2], f"pd{n}": p[3]})
        if n > 5: g = p[4:6]; Cg = C[4:6, 4:6]; o.update({f"gx{n}": g[0], f"gy{n}": g[1], f"g{n}": np.hypot(*g), f"eg{n}": np.sqrt(g @ Cg @ g) / max(np.hypot(*g), 1e-9), f"sg{n}": np.sqrt(g @ np.linalg.solve(Cg, g))})
        if n == 9: h = p[6:8]; o.update(jx=h[0], jy=h[1], j9=np.hypot(*h), sj9=np.sqrt(h @ np.linalg.solve(C[6:8, 6:8], h)))
    return o
def go(a):
    n, S = a; d, _ = store.load(n); R = []
    for q in S.itertuples():
        e = epochs(d, int(q.row))
        if len(e[0]) >= 20: R.append(dict(source_id=q.source_id, **summary(e)))
    return pd.DataFrame(R)
def inj(a):
    """a black hole of 10 Msun on a wide thermal orbit put into the epochs of quiet members"""
    n, S = a; d, _ = store.load(n); R = []; g = np.random.default_rng(int(S.source_id.iloc[0] % 2 ** 31))
    for q in S.itertuples():
        e = epochs(d, int(q.row))
        for _ in range(40):
            M, m = 10., .6; A = 10 ** g.uniform(1.3, 3.7); ec = g.uniform() ** .5 * .95; P = (A ** 3 / (M + m)) ** .5; ph = g.uniform(0, 2 * np.pi); u = np.linalg.qr(g.normal(size=(3, 3)))[0]; tt = np.linspace(-4, 4, 200); Ma = ph + 2 * np.pi * tt / P; E = Ma + ec * np.sin(Ma)
            for _ in range(60): E -= (E - ec * np.sin(E) - Ma) / (1 - ec * np.cos(E))
            x = A * M / (M + m) * (np.outer(np.cos(E) - ec, u[0]) + np.outer(np.sqrt(1 - ec * ec) * np.sin(E), u[1])) * q.plx; dx = np.interp(e[0], tt, x[:, 0]) * np.sin(e[1]) + np.interp(e[0], tt, x[:, 1]) * np.cos(e[1]); y = summary((e[0], e[1], e[2], e[3] + dx, e[4])); v = np.gradient(x[:, :2], tt, axis=0)[100] / q.plx * 4.74047; R.append(dict(source_id=q.source_id, A=A, ec=ec, P=P, dvx=v[0], dvy=v[1], **y))
    return pd.DataFrame(R)
if __name__ == "__main__":
    w = pd.read_parquet(D + "hyw.parquet"); m = sys.argv[1]
    if m == "fit": s = w[(w.r < 15) | (w.dv < 3)]; F = go; out = D + "hyacc.parquet"
    else: s = w[(w.r < 10) & (w.dv < 3) & (w.c5 / w.nt < 2) & (w.c5 - w.c7 < 15) & (w.nt > 40)].sample(60, random_state=1); F = inj; out = D + "hyinj.parquet"
    print("stars", len(s), flush=True)
    with ProcessPoolExecutor(2) as ex: d = pd.concat(ex.map(F, [(n, g) for n, g in s.groupby("file")], chunksize=4))
    d.to_parquet(out); print("DONE", len(d))
