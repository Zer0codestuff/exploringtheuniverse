"""Forecast (or fit) of the 95% limit f(M): Poisson bins in projected separation, initial power law a^-g with free g and normalisation.
Asimov data: the measured counts are only used to fix norm and slope with f = 0; `real` uses the measured counts."""
import glob, sys, numpy as np
from scipy.optimize import minimize
H = [a for a in sys.argv[1:] if a != "real"]; h = np.load(f"data/dynamics/halo_hist{H[0] if H else str()}.npz"); sky = float(h["sky"]); b = np.array([.01, .02, .04, .08, .16, .32, .64, 1.0]); real = "real" in sys.argv
k0 = [int(np.argmin(abs(h["b"] - x))) for x in b]; o, c = h["o"][k0[0]:k0[-1]].astype(float), h["c"][k0[0]:k0[-1]]
def kern(M):
    z = np.load(f"data/dynamics/macho_{M:g}.npz"); la = np.log(z["a0"]); K = []
    return z["snaps"], la, [np.digitize(x, b) - 1 for x in z["res"]]
def mod(la, dg, g, m): w = np.exp((1 - g) * (la - np.log(.03))); return np.array([w[dg[m] == k].sum() for k in range(len(b) - 1)])
def nll(p, la, dg, m, D, C, wide=0): mu = np.exp(p[0]) * mod(la, dg, p[1], m) + C + 1e-9; return (mu - D * np.log(mu)).sum() + (0 if len(p) < 3 else 0)
def fit(la, dg, m, D, C):
    best = min((minimize(nll, [np.log(max(D.sum(), 1) / max(mod(la, dg, g0, m).sum(), 1e-9)), g0], (la, dg, m, D, C), method="Nelder-Mead", options=dict(maxiter=800, xatol=1e-4, fatol=1e-4)) for g0 in (.8, 1.6)), key=lambda q: q.fun); return best
print("observed", o, "chance", np.round(c, 1), "sky", round(sky, 3))
for M in [float(x) for x in (10, 30, 100, 300, 1000, 3000, 10000)]:
    sn, la, dg = kern(M); r0 = fit(la, dg, 0, o, c); shape = np.exp(r0.x[0]) * mod(la, dg, r0.x[1], 0)
    out = []
    for name, D, C in (("full sky, f=0", shape / sky + c / sky, c / sky), ("same, pairs x3", 3 * (shape + c) / sky, 3 * c / sky), ("no stat. limit x100", 100 * (shape + c) / sky, 100 * c / sky)) if not real else (("real counts", o, c),):
        L = np.array([fit(la, dg, m, D, C).fun for m in range(len(sn))]); d2 = 2 * (L - L.min()); i = int(np.argmin(L)); f95 = np.nan
        for m in range(i + 1, len(sn)):
            if d2[m] > 2.71: f95 = np.interp(2.71, d2[m-1:m+1], sn[m-1:m+1]); break
        out.append(f"{name}: f95 {f95:.3f}" + (f" best f {sn[i]:g} dchi2(f=0) {d2[0]:.1f}" if real else ""))
    print(f"M={M:g} slope {r0.x[1]:.2f} |", " | ".join(out), flush=True)
