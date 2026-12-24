"""Goal G: narrow peak in the mass of the younger white dwarf: Gaussian (centre, width) + flat 0.3 to 1.2, from the chains; same for the older one, for the brighter one, and for single white dwarfs and the resolved pairs where chains exist."""
import numpy as np, pandas as pd; from scipy.optimize import minimize; D = "data/dynamics/dwd/"; m = pd.read_csv("nodes/white-dwarf-pairs-valley-at-1-au/masses.csv"); g = np.random.default_rng(1); X = np.arange(.2, 1.345, .01); xc = X + .005
C = {i: pd.read_parquet(D + f"mass/{i}.parquet") for i in m.source_id}; f = lambda c, k: {"younger": np.where(c.tb < c.tf, c.mb, c.mf), "older": np.where(c.tb < c.tf, c.mf, c.mb), "bright": c.mb.values}[k]
def H(k): return np.array([np.histogram(f(C[i], k), np.r_[X, 1.35])[0] / len(C[i]) for i in m.source_id]) + 1e-7
def fit(L, w=None):
    fl = ((xc > .3) & (xc < 1.2)) * .01 / .9
    def nl(p): mu, s, q = p[0], np.exp(p[1]), 1 / (1 + np.exp(-p[2])); d = np.exp(-.5 * ((xc - mu) / s)**2); d /= d.sum(); return -np.log(L @ (q * d + (1 - q) * fl)).sum()
    b = min((minimize(nl, [a, np.log(s), 1.], method="Nelder-Mead", options=dict(maxiter=600)) for a in (.48, .55) for s in (.02, .06)), key=lambda r: r.fun); return b.x[0], np.exp(b.x[1]), 1 / (1 + np.exp(-b.x[2])), b.fun
for k in ("younger", "older", "bright"):
    L = H(k)
    for a, b in ((.1, .35), (.35, .85), (.85, 2.85), (.1, .85)): j = np.where(m.a.between(a, b))[0]; r = fit(L[j]); B = np.array([fit(L[g.choice(j, len(j))])[:3] for _ in range(40)]); print(f"{k} {a} to {b}: centre {r[0]:.3f} +- {B[:, 0].std():.3f}, width {r[1]:.3f} (84%: {np.percentile(B[:, 1], 84):.3f}), share in the peak {r[2]:.2f} +- {B[:, 2].std():.2f}", flush=True)
