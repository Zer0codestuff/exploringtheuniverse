"""Share of white dwarf hosts that gained mass, from a measured speed ratio. Written before gainopen.py printed anything. Mix of three normal speed laws: ordinary pairs (speed of single stars), old hosts without gain, gainers; width as in gainopen (1.4826 x median |v|).
Usage: gainshare.py ratio error [ordinary share] [heavy|sun]"""
import sys; import numpy as np, pandas as pd; from scipy.stats import norm; from scipy.optimize import brentq
r, e = map(float, sys.argv[1:3]); c = float(sys.argv[3]) if len(sys.argv) > 3 else .28; col = (sys.argv[4] if len(sys.argv) > 4 else "heavy") + "_nogain"
m = pd.read_csv("data/dynamics/gain/model.csv"); m = m[m.b.between(.5, .7)]; F = np.linspace(0, 1, 201); print(len(m), "models, no gain %.2f to %.2f, all gain %.2f to %.2f" % (m[col].min(), m[col].max(), m[[x for x in m if x.startswith("gain")]].min().min(), m[[x for x in m if x.startswith("gain")]].max().max()))
def width(w, s): return 1.4826 * brentq(lambda x: np.dot(w, 2 * norm.cdf(x / s) - 1) - .5, .01, 20)
P = np.zeros(len(F)); each = []
for q in m.itertuples():
    for k in ("gain_0.15", "gain_0.3", "gain_0.5"):
        G = m.loc[q.Index, k]; s = np.array([.96, m.loc[q.Index, col], G]); R = np.array([width(np.array([c, (1 - c) * (1 - f), (1 - c) * f]), s) for f in F[::10]]); l = np.exp(-.5 * ((np.interp(F, F[::10], R) - r) / e)**2); P += l; each.append((R[0], F[l.argmax()]))
C = np.cumsum(P) / P.sum(); each = np.array(each); print("expected ratio without gainers, ordinary pairs included: %.2f to %.2f" % (each[:, 0].min(), each[:, 0].max())); print("share of gainers: %.2f (68%% %.2f to %.2f; 95%% %.2f to %.2f); best values over the models %.2f to %.2f" % (*[F[min(np.searchsorted(C, z), 200)] for z in (.5, .16, .84, .025, .975)], each[:, 1].min(), each[:, 1].max()))
