"""Does the disc make the clump near Leo? Sky, distance and velocity of model stars that pass the HVS Survey selection, against the 21 survey stars. Usage: lmcleo.py [key=value for Sim ...]"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcnew as X, lmcsim as L, lmchan as H; from scipy.stats import ks_2samp; import astropy.units as u; from astropy.coordinates import SkyCoord
kw = {a.split("=")[0]: float(a.split("=")[1]) for a in sys.argv[1:]}; s = L.Sim(**kw); f = X.Fit(s); w, _, _ = f.fit(); g = np.random.default_rng(4); t = H.table(); vec = lambda a, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]
n = 1500000; sv = {c: X.run(s, "disc", *c, n, g)[1] for c in X.CL}; rate = w[:5] / (f.D.sum(1) / f.n) / n; disc = pd.concat([sv[c].assign(w=rate[i] / X.EFF) for i, c in enumerate(X.CL)]); print("expected in the survey %.1f" % disc.w.sum(), "effective model stars %.0f" % (disc.w.sum()**2 / (disc.w**2).sum()))
M = dict(disc_fit=disc, disc_300_400=sv[X.CL[2]].assign(w=1.), disc_437_537=X.run(s, "disc", 437, 537, n, g)[1].assign(w=1.), centre_437_537=X.run(s, "centre", 437, 537, n, g)[1].assign(w=1.), centre_300_400=X.run(s, "centre", 300, 400, n, g)[1].assign(w=1.), centre_500_1200=X.run(s, "centre", 500, 1200, n, g, pw=-1)[1].assign(w=1.))
iso = SkyCoord(g.uniform(0, 360, 400000) * u.deg, np.degrees(np.arcsin(g.uniform(-1, 1, 400000))) * u.deg); ok = (iso.dec.deg > -4) & (iso.dec.deg < 68) & (np.abs(iso.galactic.b.deg) > 30); I = pd.DataFrame(dict(ra=iso.ra.deg[ok], dec=iso.dec.deg[ok], w=1.)); area = ok.mean()
# the real imaging footprint is smaller (12,000 square degrees); the same mask is used for every model
O = vec(t.ra, t.dec); lm = t.hvs.isin(H.LMC).values; box = lambda d: d.w[d.ra.between(155, 180) & d.dec.between(-9.5, 15.5)].sum() / d.w.sum()
kap = 1 / np.radians(8)**2; dens = lambda d, P: (np.exp(kap * (P @ vec(d.ra, d.dec).T - 1)) @ d.w.values) / d.w.sum() * kap / 2 / np.pi
pi_ = dens(I, O) ; print("stars in the Leo box: survey %d of 21, LMC stars %d of 10; isotropic share %.3f" % ((t.ra.between(155, 180) & t.dec.between(-9.5, 15.5)).sum(), (t.ra.between(155, 180) & t.dec.between(-9.5, 15.5))[lm].sum(), box(I)))
def mix(p, q): F = np.linspace(0, 1, 101); l = np.log(F[:, None] * p + (1 - F[:, None]) * q).sum(1); return F[l.argmax()], l.max() - np.log(q).sum(), (F[l > l.max() - .5].min(), F[l > l.max() - .5].max())
spread = lambda P: np.degrees(np.sqrt(np.mean(np.arccos(np.clip(P @ (P.mean(0) / np.linalg.norm(P.mean(0))), -1, 1))**2)))
for k, d in M.items():
    p = dens(d, O); fr, lr, e = mix(p, pi_); W = d.w.values / d.w.sum(); S, Bx = [], []
    for _ in range(4000): m = d.iloc[g.choice(len(d), 10, p=W)]; S.append(spread(vec(m.ra, m.dec))); Bx.append((m.ra.between(155, 180) & m.dec.between(-9.5, 15.5)).sum())
    z = d.sample(4000, weights="w", replace=True, random_state=1); vr = L.vesc14(80) * 0 + z.vr; print("%-16s n %6d Leo box %.2f | all 21 on the sky: LMC share %.2f (%.2f to %.2f), ln L over isotropic %.1f | spread of 10 stars %.0f deg (68%% %.0f to %.0f), survey %.0f, chance as tight %.3f | 7 of 10 in box: %.4f | distance: model median %.0f, p %.2f; velocity: model %.0f, p %.3f" % (k, len(d), box(d), fr, *e, lr, np.median(S), *np.percentile(S, [16, 84]), spread(O[lm]), (np.array(S) <= spread(O[lm])).mean(), (np.array(Bx) >= 7).mean(), z.R.median(), ks_2samp(z.R, t.R[lm]).pvalue, z.vr.median(), ks_2samp(z.vr, t.vrf[lm]).pvalue), flush=True)
    if k in ("disc_fit", "centre_437_537", "disc_300_400"): z[["ra", "dec", "R", "vr", "sp", "tf"]].to_csv(f"data/dynamics/lmc/leo_{k}.csv", index=False)
print("LMC stars: median distance %.0f kpc, median velocity %.0f km/s" % (t.R[lm].median(), t.vrf[lm].median()))
