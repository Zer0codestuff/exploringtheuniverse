"""Light-travel test. common(): median timing residual of every half sector over many stars (spacecraft clock errors); amp(sid, P): amplitude of the eclipse-time
modulation at the astrometric period; ltt(...): with the full astrometric orbit shape. A dark companion must give A = a_phot[au] * 499 s * sin(i)."""
import os, sys, glob, numpy as np, pandas as pd
D = "data/planets/eb/etv/"; AUS = 499.005
def load(sid): p = f"{D}{sid}.csv"; return pd.read_csv(p) if os.path.exists(p) else None
def common(fs=None, emax=15, smax=60):
    """star by star: residual to a smooth curve (neighbouring chunks within 60 d); the median over stars per (sector, half, source) is the clock error"""
    L = []
    for f in fs or glob.glob(D + "*.csv"):
        x = pd.read_csv(f); x = x[(x.err < emax)].reset_index(drop=True)
        if len(x) < 4: continue
        k = [np.where((abs(x.t - t) < 75) & (np.arange(len(x)) != i))[0] for i, t in enumerate(x.t)]
        r = [x.dt[i] - np.polyval(np.polyfit(x.t[j] - x.t[i], x.dt[j], 1), 0) if len(j) >= 3 else np.nan for i, j in enumerate(k)]
        x["r"] = r; x["half"] = x.groupby("sec").cumcount(); L.append(x[["sec", "half", "src", "r"]])
    z = pd.concat(L).dropna(); g = z.groupby(["sec", "half", "src"]).r; return g.agg(n="size", med="median", mad=lambda v: 1.48 * np.median(abs(v - np.median(v)))).reset_index()
def design(t, P, quad):
    u = (t - t.mean()) / 1000; X = [np.ones_like(t), u] + ([u ** 2] if quad else []); a = 2 * np.pi * t / P; return np.column_stack(X + [np.cos(a), np.sin(a)])
def amp(x, P, eP=0., quad=False, jit=3.):
    """best sinusoid amplitude at P (searched within 2 eP): A, error, chi2 without and with, jitter-scaled"""
    x = x[np.isfinite(x.err) & (x.err < 60)]
    if 'A' in x: x = x[(x.A > .5) & (x.A < 1.6)].copy(); jit = max(jit, 8.); x = x.groupby('coh', group_keys=False)[x.columns.tolist()].apply(lambda g: g.assign(dt=g.dt - np.polyval(np.polyfit(g.t - g.t.mean(), g.dt, 1 if len(g) > 5 else 0, w=1 / np.hypot(g.err, 8)), g.t - g.t.mean())))
    t, y, e = x.t.values, x.dt.values, np.hypot(x.err.values, jit); n = len(x)
    if n < (5 + quad): return dict(n=n, A=np.nan, eA=np.nan)
    b = None
    for p in np.linspace(P - 2 * eP, P + 2 * eP, 21 if eP > 0 else 1):
        X = design(t, p, quad) / e[:, None]; q, *_ = np.linalg.lstsq(X, y / e, rcond=None); c = ((y / e - X @ q) ** 2).sum()
        if b is None or c < b[0]: b = (c, q, X, p)
    c, q, X, p = b; X0 = X[:, :-2]; q0 = np.linalg.lstsq(X0, y / e, rcond=None)[0]; c0 = ((y / e - X0 @ q0) ** 2).sum(); nu = max(n - X.shape[1], 1); s = max(1, np.sqrt(c / nu)); C = np.linalg.pinv(X.T @ X) * s ** 2; A = np.hypot(*q[-2:]); u = q[-2:] / A
    return dict(n=n, nsec=x.sec.nunique(), span=np.ptp(t), A=A, eA=np.sqrt(u @ C[-2:, -2:] @ u), c0=c0, c1=c, Pb=p, sc=s)
