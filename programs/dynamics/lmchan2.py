"""lmchan.py with adaptive importance sampling (stars that miss the centre get a finite likelihood) and many potentials. Usage: lmchan2.py ref | grid"""
import os; os.environ.setdefault("NUMBA_NUM_THREADS", "4")
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcsim as L, lmchan as H; from scipy.stats import chi2
def like(s, r, N, g, pw=3., sig=.5):
    """ln densities (centre, disc), p-value of Han et al. for the LMC centre, ejection speed from the disc, miss distance from the centre (median, best 1%), flight time"""
    mu = np.array([r.D, r.pmra, r.pmdec, r.rv]); C = np.diag([r.eD**2, r.epr**2, r.epd**2, r.erv**2]); C[1, 2] = C[2, 1] = r.cr * r.epr * r.epd; Ci, dt = np.linalg.inv(C), np.linalg.slogdet(C)[1]; ln = lambda z, m, I, d: -.5 * np.einsum("ij,jk,ik->i", z - m, I, z - m) - .5 * d
    comp = [(mu, C)]; Z, O, B = [], [], []; tm = min(1.15 * float(H.life(r.mass)), 400.)
    for it in range(4):
        z = g.multivariate_normal(*comp[-1], N); z = z[z[:, 0] > 15]; x, v = s.gc(np.full(len(z), r.ra), np.full(len(z), r.dec), *z.T); d, q = s.back(x, v, sig=sig, pw=pw, tmax=tm); Z.append(z); O.append(d); B.append(q)
        if it == 0: c = np.cov(q[:, 3:].T); m3 = q[:, 3:].mean(0); p = chi2.sf(m3 @ np.linalg.solve(c, m3), 3); miss = np.median(q[:, 0]), np.percentile(q[:, 0], 1)
        if it < 3:                                              # next proposal: samples nearest to the centre, weighted by the measurement
            zz = np.vstack(Z); qq = np.vstack(B); lw = ln(zz, mu, Ci, dt); score = lw - .5 * (np.maximum(qq[:, 0], 0) / (1.5 / (it + 1)))**2 * (qq[:, 1] <= tm) - 1e3 * (qq[:, 1] > tm); w = np.exp(score - score.max()); w /= w.sum(); m = w @ zz; cv = (zz - m).T @ ((zz - m) * w[:, None]); comp.append((m, cv * 1.8 + np.diag([.3, 1e-3, 1e-3, .5])**2))
    Z, O = np.vstack(Z), np.vstack(O); lt = ln(Z, mu, Ci, dt); nn = [len(z) for z in [None]] if 0 else None
    lp = np.logaddexp.reduce([ln(Z, m, np.linalg.inv(c), np.linalg.slogdet(c)[1]) for m, c in comp], axis=0) - np.log(len(comp)); w = np.exp(lt - lp) * (Z[:, 0] / r.D)**4 / len(Z); a = (O[:, 0] * w); b = (O[:, 1] * w)
    return dict(lcen=np.log(max(a.sum(), 1e-300)), ldisc=np.log(max(b.sum(), 1e-300)), pcen=p, vdisc=(O[:, 2] * w).sum() / max(b.sum(), 1e-300), miss=miss[0], miss1=miss[1], neff=a.sum()**2 / max((a**2).sum(), 1e-300))
def noisy(r, t, g):
    q = t.iloc[(t.G - r.G).abs().argsort()[:4]].iloc[int(g.integers(4))]; a, b = g.normal(size=2); D = r.D * (1 + .12 * g.normal()); return pd.Series(dict(ra=r.ra, dec=r.dec, D=D, eD=.12 * D, pmra=r.pmra + q.epr * a, pmdec=r.pmdec + q.epd * (q.cr * a + np.sqrt(1 - q.cr**2) * b), epr=q.epr, epd=q.epd, cr=q.cr, rv=r.rv + q.erv * g.normal(), erv=q.erv, mass=r.mass))
def study(s, N, NM, g, pw=3., stars=H.LMC, sig=.5):
    t = H.frame(H.table()); f, M = {}, {}
    for k in ("centre", "disc"): f[k], M[k] = H.mocks(s, k, 800000, g, pw)
    n = np.log(f["centre"] / f["disc"]); R = pd.DataFrame([dict(hvs=r.hvs, **like(s, r, N, g, pw, sig)) for r in t[t.hvs.isin(stars)].itertuples()]); R["lnR"] = R.ldisc - R.lcen + n; Z = {}
    for k in M: Z[k] = np.array([(lambda o: (o["ldisc"] - o["lcen"] + n, o["pcen"]))(like(s, noisy(r, t, g), N // 3, g, pw, sig)) for r in M[k].sample(min(NM, len(M[k])), random_state=2).itertuples()]) if NM else np.zeros((0, 2))
    return R, Z, f
GRID = [{}, dict(ML=1e11), dict(ML=2e11), dict(MW=.8e12), dict(MW=1.5e12), dict(D=49.1), dict(D=50.1), dict(pm=(1.858, .385)), dict(pm=(1.910, .229), cen=(78.76, -69.19)), dict(M87=2.2e10), dict(sun=(8.0, .02, 11.1, 232.2, 7.25)), dict(sun=(8.3, .02, 12.9, 251., 7.8)), dict(reflex=0., fric=0.), dict(fric=0.), dict(rv=258.), dict(vrot=70.), dict(RD=1.), dict(RD=2.2)]
if __name__ == "__main__":
    g = np.random.default_rng(11); pd.set_option("display.width", 220)
    if sys.argv[1] == "ref":
        s = L.Sim(dt=1.); R, Z, f = study(s, 60000, 150, g, stars=H.LMC + [14, 19, 20, 13]); R.to_csv("data/dynamics/lmc/hanref.csv", index=False); np.savez("data/dynamics/lmc/hanmock.npz", **Z); print(R.round(3).to_string()); q = R[R.hvs.isin(H.LMC)]
        for cap in (3, 5, 20): S = {k: np.clip(g.choice(Z[k][:, 0], (40000, len(q))), -cap, cap).sum(1) for k in Z}; x = np.clip(q.lnR, -cap, cap).sum(); print("cap %2d: sum %.1f; disc mocks" % (cap, x), np.percentile(S["disc"], [2.5, 16, 50, 84, 97.5]).round(1), "centre mocks", np.percentile(S["centre"], [2.5, 16, 50, 84, 97.5]).round(1), "share of centre sets as high %.5f, of disc sets as low %.3f" % ((S["centre"] >= x).mean(), (S["disc"] <= x).mean()))
        for k in Z: print(k, "mocks: share with Han p-value for the centre < 0.05: %.2f, < 0.01: %.2f" % ((Z[k][:, 1] < .05).mean(), (Z[k][:, 1] < .01).mean()))
        for pw in (0., 5.): R2, _, f2 = study(s, 40000, 0, g, pw); print("speed law v^-%.0f: sum %.1f" % (pw, R2.lnR.sum()), dict(zip(R2.hvs, R2.lnR.round(1))))
        R2 = study(s, 40000, 0, g, 3., sig=1.)[0]; print("source blurred by 1 kpc: sum %.1f" % R2.lnR.sum(), dict(zip(R2.hvs, R2.lnR.round(1))))
    else:
        for kw in GRID: s = L.Sim(dt=1., **kw); R, _, f = study(s, 30000, 0, g); print(kw, "| peri %.0f Myr %.0f kpc | sum lnR %.1f |" % (s.tperi, s.rperi, R.lnR.sum()), " ".join("%d:%.1f(p%.3f)" % (r.hvs, r.lnR, r.pcen) for r in R.itertuples()), flush=True)
