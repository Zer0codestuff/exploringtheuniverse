"""Coordinator check of the four planet candidates: raw epochs, no colour calibration, own circular scan.
Per-telescope constant offsets only; jitter chosen so that the best orbit has reduced chi2 of 1."""
import sys; sys.path.insert(0, ".")
import numpy as np, pandas as pd
from scipy.optimize import brentq
from gdr4 import epochs
S = {"HD 9986": (2585856120791459584, 1.02, 3112), "GJ 371": (3847128380281953664, .684, 402.7),
     "GJ 10840": (2910909931633597312, .51, 2814), "GJ 362": (1071195187567668480, .43, 1686)}
def base(b, sel):
    s, c = np.sin(b.th), np.cos(b.th)
    cols = [s, c, s*b.t, c*b.t, b.fw]
    if b.fov.nunique() > 1: cols.append((b.fov == b.fov.max()) * 1.)
    return np.column_stack(cols)
def chi(A, w, sg):
    x, *_ = np.linalg.lstsq(A/sg[:, None], w/sg, rcond=None); r = (w-A@x)/sg; return r@r, x
def scan(b, j, P):
    b = b.reset_index(drop=True); A = base(b, None); w = b.w.values; sg = np.hypot(b.s.values, j); s, c = np.sin(b.th.values), np.cos(b.th.values)
    c0, _ = chi(A, w, sg); out = []
    for p in P:
        f = 2*np.pi*b.t.values*365.25/p; co, si = np.cos(f), np.sin(f)
        out.append(chi(np.column_stack([A, s*co, s*si, c*co, c*si]), w, sg))
    k = int(np.argmin([o[0] for o in out])); return c0, out[k][0], P[k], out[k][1][-4:]
def acc(b, j):
    A = base(b, None); s, c = np.sin(b.th.values), np.cos(b.th.values); sg = np.hypot(b.s.values, j); t2 = b.t.values**2/2
    return chi(np.column_stack([A, s*t2, c*t2]), b.w.values, sg)[0]
P = np.exp(np.linspace(np.log(20), np.log(6000), 2500))
rng = np.random.default_rng(1)
for n, (sid, M, Ppub) in S.items():
    b = epochs.load(sid); b = b[b.s < 1].reset_index(drop=True); N = len(b)
    f = lambda j: scan(b, j, P)[1] - (N - 11)
    j = brentq(f, 1e-4, .6, xtol=2e-3) if f(1e-4) > 0 else 0.
    c0, c1, pb, x = scan(b, j, P); atp = scan(b, j, np.array([Ppub]))
    a0 = np.sqrt((x**2).sum() / 2 + np.sqrt(max((x**2).sum()**2/4 - (x[0]*x[3]-x[1]*x[2])**2, 0)))
    halves = [scan(b[b.fov == v], j, P)[:3] for v in sorted(b.fov.unique())]
    # permutation null: shuffle residuals of the single-star fit
    A = base(b, None); sg = np.hypot(b.s.values, j); _, xl = chi(A, b.w.values, sg); r = b.w.values - A@xl; null = []
    for _ in range(40):
        q = b.copy(); q["w"] = A@xl + rng.permutation(r); u = scan(q, j, P[::4]); null.append(u[0]-u[1])
    print(f"{n}: N={N} jitter={1e3*j:.0f}uas single {c0:.1f} accel {acc(b,j):.1f} best {c1:.1f} at P={pb:.0f} d (at published P {atp[1]:.1f}) a0={1e3*a0:.0f}uas | per telescope "
          + "; ".join(f"{h[0]:.0f}->{h[1]:.0f} P={h[2]:.0f}" for h in halves) + f" | null gain median {np.median(null):.1f} max {max(null):.1f}", flush=True)
