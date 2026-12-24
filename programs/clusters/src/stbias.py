"""Round 10: do the published selections cut warm streams? Artificial streams with a known spread across, real errors of every member, DR3 errors for the selection (DR3 and DR4 errors correlated 0.6: DR3 data are the first half of DR4), published cuts, then a fit with DR4 errors."""
import sys, numpy as np, pandas as pd; A = sys.argv[1:]; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import ststream as S; from scipy.optimize import minimize_scalar
rng = np.random.default_rng(3); K = S.K
def sig(y, e):
    """maximum likelihood spread of y with errors e"""
    f = lambda l: (np.log(np.exp(2 * l) + e**2) + (y - y.mean())**2 / (np.exp(2 * l) + e**2)).sum(); return np.exp(minimize_scalar(f, bounds=(-4, 4), method="bounded").x)
def trial(d, e4, e3, s, box, N=300):
    """box(m1, m2, e3) True if kept; motions in mas/yr about the track"""
    o = []
    for _ in range(N):
        n = len(e4); z = rng.normal(size=(2, n)); w = rng.normal(size=(2, n)); t = rng.normal(size=(2, n)) * s / K / d; m4 = t + z * e4; m3 = t + (.6 * z + .8 * w) * e3; k = box(m3[0], m3[1], e3); o.append((k.mean(), sig((m4[1] * K * d)[k], (e4 * K * d)[k]), sig(m4[1] * K * d, e4 * K * d)))
    return np.mean(o, 0), np.std(o, 0)
if __name__ == "__main__":
    m = pd.read_parquet("data/clusters/r10/stars.parquet"); m = m[m.source_id.notna() & (m.ruwe < 1.4)]; e4 = 1.09 * np.sqrt(m.pmra_error * m.pmdec_error).values; e3 = np.hypot(np.sqrt(m.PM_RA_ERR * m.PM_DEC_ERR).values, 0.); d = 8.3; k = e4 * K * d < 5; sel = [("GD-1 box 2 mas/yr on both motions", lambda a, b, e: (np.abs(a) < 2) & (np.abs(b) < 2)), ("GD-1 box and special tiles (offset < 2 + 2.5 error)", lambda a, b, e: (np.abs(a) < 2) & (np.abs(b) < 2) & (np.hypot(a, b) < 2 + 2.5 * e))]
    for l, b in sel:
        for s in (3., 5., 8.): a, q = trial(d, e4[k], e3[k], s, b, 100); print("%-52s true %.0f km/s: kept %.4f, spread found %.2f +- %.2f (without cut %.2f)" % (l, s, a[0], a[1], q[1], a[2]))
