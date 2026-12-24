"""Round 9b: spread of GD-1 across the stream from DR4 motions.
gdfit.py mock : artificial data with the real stars' places, errors and velocities errors (known answers); gdfit.py open : the real motions (ONCE).
Model per star: place phi2, velocity V, motion along and across (km/s at the track distance), each Gaussian with own spread plus measurement error, for a thin and a wide component, and an even background."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import gdmodel as g, ejorb as J, gdqso2 as Q
from scipy.optimize import minimize
FA, FL = 1.09, 1.07; W = dict(p=6., v=30., a=75., u=75.); VS = g.RG @ g.SV; LK = np.log; DR3 = "dr3" in sys.argv
def stars():
    """selection FROZEN: published DESI sample, -60 < phi1 < 0, same id in DR4, good astrometry, error across below 5 km/s. The motion across is not used."""
    m = pd.read_parquet("data/clusters/r10/stars.parquet"); m = m[m.source_id.notna()].copy(); m["ruwe"] = m.ruwe.fillna(9.); f1, f2, m1, m2, e1, e2 = Q.frame(m)
    a = np.radians(f1); r3 = Q.frame(m.assign(pmra=m.PM_RA, pmdec=m.PM_DEC))[2]; d = (VS @ np.array([-np.sin(a), np.cos(a), 0 * a])) / J.k / (m.PM_PHI1 - r3)     # distance of the stream track used by the authors, from their own reflex correction (DISTMOD is the distance of each single star: error of the first opening)
    if DR3: m1, m2, e1, e2 = Q.frame(m.assign(pmra=m.PM_RA, pmdec=m.PM_DEC, pmra_error=m.PM_RA_ERR, pmdec_error=m.PM_DEC_ERR))[2:]; e1, e2 = e1 / FL, e2 / FA
    m["d"] = d; m["f1"] = f1; m["f2"] = f2; m["ea"] = J.k * d * e1 * FL; m["eu"] = J.k * d * e2 * FA; m["m1raw"], m["m2raw"] = m1, m2
    return m[m.phi1.between(-60, 0) & (m.ruwe < 1.4) & (m.ipd_frac_multi_peak < 10) & (m.eu < (15 if DR3 else 5))].copy()
def data(m):
    """places, velocities and motions relative to the published tracks (tracks from DR3 and DESI), reflex of the Sun taken out at the track distance"""
    a, b = np.radians(m.f1.values), np.radians(m.f2.values); p = np.array([-np.sin(a), np.cos(a), 0 * a]); q = np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]); kd = J.k * m.d.values
    al = kd * (m.m1raw.values - (m.PM_PHI1 - m.DELTA_PM_PHI1).values) + VS @ p; ac = kd * (m.m2raw.values - (m.PM_PHI2 - m.DELTA_PM_PHI2).values) + VS @ q
    return dict(x=m.phi1.values / 30 + 1, p=m.DELTA_PHI2.values, v=m.DELTA_VGSR.values, a=al, u=ac, ev=np.hypot(m.V_ERR.values, .5), ea=m.ea.values, eu=m.eu.values)
N0 = ["pt", "pc", "ptS", "vtS", "atS", "utS", "pcS", "vcS", "acS", "ucS"]
def lnL(t, D, nb=1, each=False):
    """t: logit shares (2), ln spreads thin (phi2, V, along, across per bin), ln spreads wide (4), track corrections (3 per quantity, quadratic in phi1), offsets of the wide part (4)"""
    k = 2; st = t[k:k + 3]; k += 3; su = t[k:k + nb]; k += nb; sc = t[k:k + 4]; k += 4; T = t[k:k + 12].reshape(4, 3); k += 12; oc = t[k:k + 4]; x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); w = np.exp(np.r_[0, t[0], t[1]] - max(0, t[0], t[1])); w = w / w.sum()                # background, thin, wide
    out = np.log(w[0]) - sum(LK(2 * W[q]) for q in "pvau"); lt, lc = np.log(w[1]) + 0 * x, np.log(w[2]) + 0 * x; sb = np.exp(su)[D["bin"]] if nb > 1 else np.exp(su[0])
    for j, (q, e) in enumerate((("p", 0.), ("v", D["ev"]), ("a", D["ea"]), ("u", D["eu"]))):
        r = D[q] - T[j] @ P; s = np.sqrt((np.exp(st[j]) if j < 3 else sb)**2 + e**2); lt = lt - .5 * (r / s)**2 - LK(s) - .9189; s = np.sqrt(np.exp(2 * sc[j]) + e**2); lc = lc - .5 * ((r - oc[j]) / s)**2 - LK(s) - .9189
    if each: Z = np.logaddexp(np.logaddexp(out, lt), lc); return np.exp(lt - Z), np.exp(lc - Z)
    pr = -.5 * ((T[:, 1:] / np.array([.5, 5, 10, 5])[:, None])**2).sum() - .5 * (oc / np.array([1, 5, 20, 5]))**2 @ np.ones(4) - .5 * ((np.r_[st, su, sc] - 0) / 3.)**2 @ np.ones(7 + nb) - (1e6 if np.exp(sc[0]) < 1.5 * np.exp(st[0]) else 0)
    v = np.logaddexp(np.logaddexp(out, lt), lc).sum() + pr; return v if np.isfinite(v) else -1e12
def start(nb): return np.r_[1.8, 1.1, LK(.23), LK(2.3), LK(2.6), np.full(nb, 0.3), LK(2.), LK(6.), LK(30.), LK(3.5), np.zeros(12), 0, 0, 0, 0]
def run(D, nb=1, n=16000, seed=0):
    """maximum, then an adaptive Metropolis chain; returns samples"""
    f = lambda t: lnL(t, D, nb); x = start(nb); r = minimize(lambda t: -f(t), x, method="Powell", options=dict(maxiter=25, ftol=1e-5)); x = r.x; rng = np.random.default_rng(seed); S = np.diag(np.r_[.15, .15, .05, .12, .15, np.full(nb, .2), .08, .15, .15, .15, np.tile([.03, .05, .05], 1), np.tile([.2, .3, .3], 3), .15, .5, 2, .4]**2) * .05; c = np.linalg.cholesky(S); L = f(x); out = []; acc = 0; sc = 1.
    for i in range(n):
        y = x + sc * c @ rng.normal(size=len(x)); l = f(y)
        if np.log(rng.random()) < l - L: x, L = y, l; acc += 1
        out.append(x.copy())
        if i % 400 == 399:
            sc *= np.exp((acc / 400 - .25)); acc = 0
            if i in range(1199, n // 2, 400): c = np.linalg.cholesky(np.cov(np.array(out[i // 2:]).T) * 2.4**2 / len(x) + 1e-9 * np.eye(len(x))); sc = min(max(sc, .3), 1.5)
    return np.array(out[n // 2:])
def summ(S, nb=1): q = lambda k: tuple(np.round(np.exp(np.percentile(S[:, k], [50, 16, 84, 2.5, 97.5])), 2)); return dict(thin_V=q(3), thin_along=q(4), **{"thin_across%d" % b: q(5 + b) for b in range(nb)}, wide_V=q(6 + nb), wide_along=q(7 + nb), wide_across=q(8 + nb), thin_width=q(2), wide_width=q(5 + nb))
def mock(D, sut, suc, rng, fb=.1, fc=.3):
    n = len(D["x"]); k = rng.choice(3, n, p=[fb, 1 - fb - fc, fc]); z = lambda a, b: np.where(k == 1, rng.normal(0, 1, n) * a, rng.normal(0, 1, n) * b); M = dict(D); bg = k == 0
    for q, a, b, e in (("p", .23, 2.18, 0), ("v", 2.3, 6.05, D["ev"]), ("a", 2.6, 35., D["ea"]), ("u", sut, suc, D["eu"])): y = z(a, b) + e * rng.normal(0, 1, n) + (.3 if q != "p" else .02) * D["x"]; y[bg] = rng.uniform(-W[q], W[q], bg.sum()); M[q] = np.clip(y, -W[q], W[q])
    return M
if __name__ == "__main__":
    m = stars(); D = data(m); D["bin"] = np.clip(((m.phi1.values + 60) // 20).astype(int), 0, 2); print("stars", len(m), "in thirds", np.bincount(D["bin"]), "median error across %.2f, along %.2f, velocity %.2f km/s" % (np.median(D["eu"]), np.median(D["ea"]), np.median(D["ev"])), "| beyond the windows in V, phi2: %d %d" % ((abs(D["v"]) > W["v"]).sum(), (abs(D["p"]) > W["p"]).sum()), flush=True)
    if sys.argv[1] == "mock":
        k0 = int(sys.argv[2]); rng = np.random.default_rng(100 + k0)
        for a, c in ((.5, 1.), (1., 3.5), (2., 6.), (4.5, 6.))[k0::3]:
            for r in range(3): s = summ(run(mock(D, a, c, rng), n=10000, seed=r)); print("true thin %.1f wide %.1f | thin across %s wide across %s | V %s %s" % (a, c, s["thin_across0"], s["wide_across"], s["thin_V"][:3], s["wide_V"][:3]), flush=True)
    if sys.argv[1] == "open":
        o = lambda s: json.dumps(s, default=float); S = run(D, 1, 24000); print("ALL     ", o(summ(S))); np.save("data/clusters/r10/open1.npy", S[::10]); S = run(D, 3, 24000, 1); print("3 PARTS ", o(summ(S, 3))); np.save("data/clusters/r10/open3.npy", S[::10])
