"""B0 verdict: shape of R(P). Poisson likelihood of cluster counts given field counts, velocities 20-2000 d and astrometry 0.4-13 yr; flat, power law, and step (R = 1 below Pb). Writes data/clusters/b0_bins.csv"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import rvrate as R, compare as C
from scipy.optimize import minimize_scalar, minimize
from scipy.special import gammaln
def lnL(k, b, e): m = b + e; return np.sum(k * np.log(np.maximum(m, 1e-12)) - m - gammaln(k + 1))
def fit(T, lab):
    """T rows: P, kf, bf, ef, kc, bc, ec. Field rate profiled per bin."""
    P, kf, bf, ef, kc, bc, ec = np.array(T, float).T
    def L(Ri):
        s = 0
        for i in range(len(P)): r = np.linspace(0, max(3 * kf[i], 5) / ef[i], 3000)[1:]; s += np.max(kf[i] * np.log(bf[i] + ef[i] * r) - bf[i] - ef[i] * r + kc[i] * np.log(bc[i] + ec[i] * r / Ri[i] + 1e-12) - bc[i] - ec[i] * r / Ri[i])
        return s
    G = np.exp(np.linspace(np.log(1), np.log(40), 120)); f = np.array([L(np.full(len(P), g)) for g in G]); L0 = f.max(); S = np.linspace(-1, 1.5, 51); g = np.array([[L(g * (P / 400) ** s) for g in G[::3]] for s in S]); p = g.max(1); L1 = p.max(); m = S[p > L1 - .5]; m2 = S[p > L1 - 2]
    B = [30, 60, 146, 500, 1000]; h = np.array([[L(np.where(P < b, 1., g)) for g in G[::3]] for b in B]); j = np.unravel_index(h.argmax(), h.shape)
    print(f"{lab}: flat R = {G[f.argmax()]:.2f}, lnL 0 | power law slope {S[p.argmax()]:.2f} (68% {m[0]:.2f} to {m[-1]:.2f}, 95% {m2[0]:.2f} to {m2[-1]:.2f}), 2dlnL {2*(L1-L0):.1f} | step R=1 below {B[j[0]]} d then {G[::3][j[1]]:.1f}, 2dlnL {2*(h.max()-L0):.1f}; steps", dict(zip(B, np.round(2 * (h.max(1) - L0), 1))))
if __name__ == "__main__":
    d = R.load(); base = (d.c0 > .85) & ((d.c0 > 1.2) | ~d.MG0.between(.1, .9)) & (d.P < 1990) & (d.n >= 8) & (d.MG0 > -2.5); c, f = C.load(); rs = set(pd.read_parquet("data/clusters/retro.parquet").source_id); O = []
    for fl, K, TC in ((.5, 0, 28), (.9, 4, 28), (.9, 4, 25), (.75, 4, 25)):
        d["det"] = base & (d.fill < fl) & (d["T"] > TC) & (d.K > K)
        for nm, F, A in (("all", d[~d.cl], f), ("retro", d[~d.cl & d.retro], f[f.source_id.isin(rs)])):
            T = []; 
            for lo, hi in ((20, 60), (60, 146), (146, 500), (500, 1000), (1000, 2000)): x, y = R.tab(F, lo, hi), R.tab(d[d.cl], lo, hi); T.append((np.sqrt(lo * hi), x[0], x[3], x[2], y[0], y[3], y[2])); O.append(dict(set=nm, fill=fl, K=K, TC=TC, kind="velocity", lo=lo, hi=hi, kf=x[0], bf=x[3], ef=x[2], kc=y[0], bc=y[3], ec=y[2], R=R.ratio(x, y)[0], Rlo=R.ratio(x, y)[1], Rhi=R.ratio(x, y)[2]))
            fit(T, f"velocities, {nm}, fill < {fl}, K > {K}, T > {TC}"); TA = []
            for lo, hi in ((.4, 2.2), (2.2, 4.5), (4.5, 13)): x, y = C.rate(A, P=(lo, hi)), C.rate(c, P=(lo, hi)); TA.append((np.sqrt(lo * hi) * 365.25, x[0], x[3], x[2], y[0], y[3], y[2])); O.append(dict(set=nm, fill=fl, K=K, TC=TC, kind="astrometry", lo=lo * 365.25, hi=hi * 365.25, kf=x[0], bf=x[3], ef=x[2], kc=y[0], bc=y[3], ec=y[2], R=C.ratio(x, y)[0], Rlo=C.ratio(x, y)[1], Rhi=C.ratio(x, y)[2]))
            fit(T[:2] + TA, "   + astrometry above 146 d (velocities only below)")
    pd.DataFrame(O).to_csv("data/clusters/b0_bins.csv", index=False)
