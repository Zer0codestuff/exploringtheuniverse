"""theta_E and mass of published long events: Gaia epoch astrometry (visit-merged) with the published light-curve solution as Gaussian prior (t0, u0, tE, piEN, piEE, geocentric frame at t0,par = t0 rounded). theta_E is linear, flat prior >= 0; extra visit noise is profiled.
Prints per solution: theta_E, chi2 without lens and with lens, mass = theta_E / (8.144 piE), fraction above 1.4 and 2.3 solar masses, and the chi2 of the Gaia G light curve under the published solution (check of the sign conventions).
pubfit.py [null] name ...   (null: the same with the event moved by whole years where no lens can be)"""
import os, sys, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
import pubpie as P, ofit, ephem; from gdr4 import epochs; K = 8.144; SV = np.array([0., .05, .1, .15, .2, .3, .45, .7])
yr = lambda hjd: (hjd - 7936.875) / 365.25
def dsun(t, tp, ra, de):
    """Sun offset (east, north, AU) minus its tangent at tp: (delta E, delta N) of Gould 2004. ephem.factors gives barycentric parallax factors of an observer at the Earth: apparent shift of a source at 1 kpc = factor (mas)."""
    f = lambda x: np.array(ephem.factors(np.atleast_1d(x) * ephem.YR + ephem.TREF, ra, de)); h = 1 / 365.25; a, v = f(tp), (f(tp + h) - f(tp - h)) / (2 * h); return f(t) - a - v * (np.atleast_1d(t) - tp)
def vec(t, q, tp, ra, de):
    """source minus lens (E, N) in Einstein radii."""
    t0, u0, tE, pN, pE = q; dE, dN = dsun(t, tp, ra, de); p = np.hypot(pN, pE); nE, nN = pE / p, pN / p; tau = (t - t0) / tE + pN * dN + pE * dE; b = u0 - dN * pE + dE * pN; return -(tau * nE + b * nN), -(tau * nN - b * nE)
def data(sid):
    b = epochs.load(sid).astype(float).sort_values("t"); v = [b.t.values, b.th.values, b.w.values, b.s.values, np.ones(len(b)), b.fw.values, b.fw.values * 0, b.fw.values * 0]; V = ofit.visits(v, 0.); return V[0], V[1], V[2], np.hypot(V[3], .035), V[5]
def fit(d, ra, de, s, n=1500, dt=0., seed=1, g=0.):
    t, th, y, e, fw = d; S, C = np.sin(th), np.cos(th); X5 = np.column_stack([S, C, fw, t * S, t * C]); rg = np.random.default_rng(seed); t0 = yr(s.t0) + dt; tp = t0; O = []; Q = np.column_stack([rg.normal(t0, s.t0_e / 365.25, n), rg.normal(s.u0, s.u0_e, n), rg.normal(s.tE, s.tE_e, n) / 365.25, rg.normal(s.pN, max(s.pN_e, .001), n), rg.normal(s.pE, max(s.pE_e, .001), n)]); Q[0] = [t0, s.u0, s.tE / 365.25, s.pN, s.pE]; base = None
    for sv in SV:
        W = 1 / np.hypot(e, sv); A = X5 * W[:, None]; Qr, _ = np.linalg.qr(A); r0 = y * W; r0 = r0 - Qr @ (Qr.T @ r0); c0 = r0 @ r0; ld = -2 * np.log(W).sum()
        if base is None or c0 + ld < base[0]: base = (c0 + ld, sv, c0)
        for k in range(n if sv < 5 else 0):
            q = Q[k]; x, z = vec(t, q, tp, ra, de); u2 = x * x + z * z; f = 1 / (u2 + 2)
            if g > 0: Amp = (u2 + 2) / np.sqrt(u2 * (u2 + 4)); f = f * Amp / (Amp + g)
            D = (S * x + C * z) * f * W; D = D - Qr @ (Qr.T @ D); dd = D @ D; a = (D @ r0) / dd; O.append((k, sv, a, dd ** -.5, c0 - a * a * dd * (a > 0) + ld, c0 - a * a * dd * (a > 0)))
    O = np.array(O); from scipy.stats import norm; a, sg = O[:, 2], O[:, 3]; lw = -.5 * (O[:, 4] - O[:, 4].min()) + np.log(sg) + np.log(np.maximum(norm.cdf(a / sg), 1e-12)); w = np.exp(lw - lw.max()); i = rg.choice(len(w), 20000, p=w / w.sum()); from scipy.stats import truncnorm; thE = truncnorm.rvs(-a[i] / sg[i], np.inf, a[i], sg[i], random_state=2); pi = np.hypot(Q[O[i, 0].astype(int), 3], Q[O[i, 0].astype(int), 4]); j = O[:, 4].argmin(); return dict(thE=thE, pi=pi, M=thE / K / pi, dL=base[0] - O[j, 4], sv=O[j, 1], chi0=base[2], sv0=base[1], best=O[j, 2], ebest=O[j, 3], chi=O[j, 5], n=len(t), evid=np.log(np.mean(np.exp(-.5 * (O[:, 4] - base[0])) * sg)))
def light(sid, s, ra, de):
    p = epochs.load_phot(sid); 
    if len(p) < 10: return np.nan, np.nan, 0
    t, m, e = p.t.values.astype(float), p.m.values.astype(float), np.hypot(p.e.values.astype(float), .005); o = []
    for sg in (1, -1):
        q = [yr(s.t0), sg * s.u0, s.tE / 365.25, s.pN, s.pE]; x, z = vec(t, q, yr(s.t0), ra, de); u2 = x * x + z * z; A = (u2 + 2) / np.sqrt(u2 * (u2 + 4)); r = (m + 2.5 * np.log10((A + s.g) / (1 + s.g))) ; r = (r - np.median(r)) / e; o.append((np.minimum(r * r, 25)).sum())
    return o[0], o[1], len(t)
if __name__ == "__main__":
    a = sys.argv[1:]; null = "null" in a; a = [x for x in a if x != "null"]; o = pd.read_csv(P.D + "/papers.csv"); b = pd.read_csv(P.D + "/papers_id.csv"); o["source_id"] = b.source_id.values; f3 = lambda x: "%.2f (%.2f to %.2f)" % tuple(np.quantile(x, [.5, .16, .84]))
    for n in a:
        z = o[o.name == n]; sid = int(z.source_id.iloc[0]); ra, de = z.ra.iloc[0], z.dec.iloc[0]; d = data(sid); print("\n%s  Gaia DR4 %d  visits %d" % (n, sid, len(d[0])))
        for s in z.itertuples():
            r = fit(d, ra, de, s, g=max(s.g, 0.)); l = light(sid, s, ra, de); print(f"  {s.ref} sol {s.sol:3s} tE {s.tE:.0f} u0 {s.u0:+.3f} piE ({s.pN:+.3f},{s.pE:+.3f}) blend {s.g:+.2f} | thE {f3(r['thE'])} best {r['best']:.2f} +- {r['ebest']:.2f}  dL {r['dL']:.1f}  chi2 {r['chi0']:.0f} (sv {r['sv0']}) -> {r['chi']:.0f} (sv {r['sv']}) | M {f3(r['M'])}  P(M>1.4) {(r['M']>1.4).mean():.3f}  P(M>2.3) {(r['M']>2.3).mean():.3f}  5% {np.quantile(r['M'],.05):.2f} | G chi2 {l[0]:.0f}, u0 sign flipped {l[1]:.0f}, n {l[2]}", flush=True)
            if null: print("     null, event moved by k years: dL", " ".join("%+d: %.1f (%.2f)" % (k, q["dL"], q["best"]) for k in (-3, -2, -1, 1, 2, 3) if d[0][0] < yr(s.t0) + k < d[0][-1] for q in [fit(d, ra, de, s, n=60, dt=float(k))]))
