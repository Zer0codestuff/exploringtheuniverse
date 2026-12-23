"""Re-derive the headline numbers. About 15 minutes, most of it the light test (two versions, 4 minutes each); `verify.py quick` skips it and the downloads.
Needs numpy, scipy, pandas, pyarrow, scikit-learn, joblib, astropy, numba, requests."""
import os, sys, io, time, subprocess, numpy as np, pandas as pd
from scipy.optimize import minimize; from scipy.stats import norm, ks_2samp
H = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path.insert(0, H + "lib"); g = np.random.default_rng(3); quick = "quick" in sys.argv
d = pd.read_csv(H + "gams_light.csv.gz"); q = pd.read_csv(H + "quiet_light.csv.gz")
if not quick:
    import requests, irsa, gdr4.epochs as ep, orbfit as O; from gdr4 import fit; ep.CACHE = H + "cache"
    print("1. the published sample, from the TAP service of its authors")
    Q = "select source_id, period, eccentricity, m1, q_min, p_tr, gamma, parallax_corrected, fraction_outside, m1_flag_m, q_nss41_orbit_cuts from gams_dr4.catalog_default where p_tr < 0.01 and period < 2000 and parallax_corrected > 0.5 and fraction_outside <= 0.5"
    for k in range(8):
        try: x = pd.read_csv(io.StringIO(requests.post("https://tap.gams-triage.org/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q, MAXREC="100000"), timeout=600).text)); x["q_min"]; break
        except Exception: time.sleep(15 * (k + 1))
    t = lambda s: s.astype(str).str.lower().isin(["true", "t", "1"]); x = x[t(x.q_nss41_orbit_cuts) & ~t(x.m1_flag_m)]; m2 = x.q_min * x.m1; print("   %d companions, %d below 0.9 Msun (median e %.2f), %d above (median e %.2f), %d of 1.2 to 2.5; same stars as in the table here: %s" % (len(x), (m2 < .9).sum(), x.eccentricity[m2 < .9].median(), (m2 >= .9).sum(), x.eccentricity[m2 >= .9].median(), m2.between(1.2, 2.5).sum(), set(x.source_id) == set(d.source_id)))
    print("2. photometry again from IRSA"); s = pd.concat([d[d.m2 >= .9], d[d.m2 < .9].sample(300, random_state=1), q.sample(300, random_state=1)]); n = irsa.both(s); s = s.set_index("source_id")
    for b in ("j_m", "h_m", "k_m", "w1mpro", "w2mpro"): y = (n[b].reindex(s.index) - s[b]).dropna(); print("   %s: %d stars, %d differ by more than 0.002 mag" % (b, len(y), (y.abs() > .002).sum()))
    print("3. light test, versions A (metallicity and extinction of GSP-Phot) and B (observed colour only)")
    for v in "AB": subprocess.run([sys.executable, H + "lib/run.py", v], check=True)
    for v in "AB": p = d.source_id.map(pd.read_csv(H + f"p_{v}.csv").set_index("source_id").p); k = p.notna() & d["p_dark_" + v].notna() & d.m2.between(.8, 2.5); print("   version %s: probabilities equal to the table within 0.05 for %.1f%% of %d stars" % (v, 100 * ((p - d["p_dark_" + v])[k].abs() < .05).mean(), k.sum()))
d["ok"] = (d.p_dark_A > .8) & (d.p_dark_B > .8); x = d[d.m2.between(1.2, 2.5)]; print("4. star by star: of %d with photometry at 1.2 to 2.5 Msun, %d dark in both versions, %d in neither" % (x.p_dark_A.notna().sum(), x.ok.sum(), ((x.p_dark_A < .2) & (x.p_dark_B < .2)).sum()))
print("5. eccentricities of the companions that are dark in both versions"); e = d.eccentricity; d["P"] = d.period / 365.25
for lo, hi in ((.55, .75), (.8, .95), (.95, 1.2), (1.2, 1.4), (1.4, 2.5)): y = d[d.ok & d.m2.between(lo, hi)]; print("   %.2f to %.2f Msun: %4d, mean e %.2f, median %.2f, share below 0.15 %.2f" % (lo, hi, len(y), y.eccentricity.mean(), y.eccentricity.median(), (y.eccentricity < .15).mean()))
sA = d.gamma * d.sigma_amrf / d.amrf; sM = np.maximum((d.m1_upper - d.m1_lower) / 2, .05 * d.m1); a = lambda w, M: w / (w + M)**(2 / 3); d["z80"] = (d.gamma - a(.8, d.m1)) / np.hypot(sA, (a(.8, d.m1 - sM) - a(.8, d.m1 + sM)) / 2)
def perm(y, h, s, n=20000):
    y = y - pd.Series(y).groupby(s).transform("mean").values; o = y[h].mean(); I = [np.flatnonzero(s == k) for k in np.unique(s)]; c = 0
    for _ in range(n):
        z = h.copy()
        for i in I: z[i] = h[g.permutation(i)]
        c += y[z].mean() >= o - 1e-12
    return (c + 1) / (n + 1)
for nm, k in (("all", d.z80 > -99), ("pull 3 sigma above a 0.80 Msun white dwarf", d.z80 > 3)):
    y = d[d.ok & (d.m2.between(.55, .75) | d.m2.between(.95, 1.2) & k)].reset_index(drop=True); h = (y.m2 > .9).values; s = pd.qcut(y.P, 4, labels=False).values * 10 + pd.qcut(y.m1, 4, labels=False).values; print("   0.95 to 1.2 Msun, %s: %d, mean e %.2f against %.2f of %d ordinary ones, p (matched in period and host mass) %.5f" % (nm, h.sum(), y.eccentricity[h].mean(), y.eccentricity[~h].mean(), (~h).sum(), perm(y.eccentricity.values, h, s)))
y = d[d.ok & d.m2.between(.45, .8)]; print("   ordinary ones lifted above 0.95 Msun by Gaussian errors: %.1f of %d expected; with errors twice as large %.0f" % (norm.sf((a(.95, y.m1) - y.gamma) / (y.gamma * np.hypot(y.sigma_amrf / y.amrf, .02))).sum(), len(y), norm.sf((a(.95, y.m1) - y.gamma) / (2 * y.gamma * np.hypot(y.sigma_amrf / y.amrf, .02))).sum()))
l = pd.read_csv(H + "luminous.csv.gz"); w = d[d.ok & d.P.between(2, 5.5)]; l = l[l.P.between(2, 5.5)]; A_, B_, C_ = (w.eccentricity[w.m2.between(lo, hi)] for lo, hi in ((.95, 1.2), (1.2, 1.4), (1.4, 2.5))); print("   periods of 2 to 5.5 yr, mean e: 0.95 to 1.2 Msun %.2f (%d), 1.2 to 1.4 %.2f (%d), 1.4 to 2.5 %.2f (%d), KS p of the first against the others %.2f, %.2f; luminous companions within 350 pc %.2f (%d), KS p %.1e" % (A_.mean(), len(A_), B_.mean(), len(B_), C_.mean(), len(C_), ks_2samp(A_, B_).pvalue, ks_2samp(A_, C_).pvalue, l.e.mean(), len(l), ks_2samp(A_, l.e).pvalue))
print("6. selection: dark companions with the same flat eccentricities through the cuts of the published sample"); s = pd.read_csv(H + "selection.csv.gz")
for gr, m in (("ordinary", .62), ("heavy", .62), ("heavy", 1.05), ("heavy", 1.3)): y = s[(s.group == gr) & (s.m2 == m)]; z = y[y.sel]; print("   %.2f Msun on the scans of %s hosts: %d injected, mean e %.2f, selected %.2f, mean e out %.2f; selected share by e (steps of 0.2)" % (m, gr, len(y), y.e0.mean(), y.sel.mean(), z.e.mean()), y.groupby(pd.cut(y.e0, [0, .2, .4, .6, .8, .95])).sel.mean().round(2).tolist())
o = pd.read_csv(H + "own_orbits.csv"); print("7. own fits of the raw epochs (G < 16): %d stars, %d fits hold" % (len(o), o.ok.sum())); y = o[o.ok]
for lo, hi in ((.5, .8), (.95, 1.2), (1.2, 2.5)): z = y[y.m2.between(lo, hi)]; print("   %.2f to %.2f Msun: %d, mean e %.3f (DR4 %.3f), ratio of the pulls %.3f" % (lo, hi, len(z), z.e.mean(), z.e_dr4.mean(), (z.A / z.A_dr4).median()))
print("8. velocities against the curve predicted from the astrometric orbit; s = measured over predicted, 1 for a dark companion")
def nl(p_, v, ev, p, y=None): f = 1 + 1 / (1 + np.exp(-p_[-2])); w = .9 / (1 + np.exp(-p_[-1])); S2 = (ev * f)**2 + .09; z = v - p_[0] - (p_[1] if y is None else y) * p; return -np.log((1 - w) * np.exp(-.5 * z**2 / S2) / np.sqrt(2 * np.pi * S2) + w / 1500).sum() + .02 * ((p_[-2] + 2)**2 + (p_[-1] + 2)**2)
o_ = dict(xatol=1e-3, fatol=1e-4, maxiter=1500); ce = lambda v: np.median(v[np.abs(v - v[np.array([np.sum(np.abs(v - x) < 25) for x in v]).argmax()]) < 25])
def slope(v, ev, p):
    m = ce(v); x = min((minimize(nl, [m + c, y, -2, -1], (v, ev, p), method="Nelder-Mead", options=o_) for y in (-1, -.3, .3, 1) for c in (-8, 0, 8)), key=lambda z: z.fun); q = x.x; pr = lambda y: min(minimize(nl, [c, q[2], q[3]], (v, ev, p, y), method="Nelder-Mead", options=o_).fun for c in (q[0], m)); return abs(q[1]), 1 / max((pr(q[1] + .05) + pr(q[1] - .05) - 2 * pr(q[1])) / .0025, 1e-9)**.5, pr(0.) - x.fun
SG = np.linspace(0, 2, 21)
def common(v, ev, p): m = ce(v); L = lambda y: -min(minimize(nl, [m + c, -2, -1], (v, ev, p, y), method="Nelder-Mead", options=dict(xatol=1e-2, fatol=1e-3)).fun for c in (-8, 0, 8)); return np.array([np.logaddexp(L(y), L(-y)) for y in SG])
V = pd.read_csv(H + "velocities.csv.gz"); K = pd.read_csv(H + "velocity_stars.csv").set_index("source_id"); R = {}
for i, z in V.groupby("source_id"): R[i] = slope(z.rv.values, z.rv_err.values, z.predicted.values)
K["s"], K["es"], K["dl"] = (K.index.map({i: r[k] for i, r in R.items()}) for k in range(3)); K["one"] = (K.es < .25) & (K.dl > 8); k = K[K.one & (K.Kerr / K.K < .1)]; print("   %d stars with epoch velocities, %d decide alone (error of s < 0.25, ln L gain > 8)" % (len(K), K.one.sum()))
for nm, z in (("prediction better than 10%", k), ("  1.2 to 2.5 Msun", k[k.m2 >= 1.2]), ("  0.8 to 1.2 Msun", k[(k.group == "heavy") & (k.m2 < 1.2)]), ("  eccentricity above 0.3", k[k.e > .3])): w = 1 / (z.es**2 + (z.s * z.Kerr / z.K)**2); m = (w * z.s).sum() / w.sum(); print("   %-28s %2d stars: mean s %.3f +- %.3f, chi2 %.0f, median e %.2f" % (nm, len(z), m, w.sum()**-.5, (w * (z.s - m)**2).sum(), z.e.median()))
z = K[K.one & (K.group == "heavy") & (K.P > .3)]; print("   heavy, period above 0.3 yr, decided alone: %d, median e %.2f, with e > 0.3: %d at 0.8 to 1.2 Msun, %d at 1.2 to 2.5" % (len(z), z.e.median(), ((z.e > .3) & (z.m2 < 1.2)).sum(), ((z.e > .3) & (z.m2 >= 1.2)).sum())); K.round(4).to_csv(H + "velocity_results.csv")
for nm, lo, hi in (("0.8 to 1.2", .8, 1.2), ("1.2 to 2.5", 1.2, 2.5)):
    I = K.index[(K.group == "heavy") & (K.e > .3) & K.m2.between(lo, hi) & ~K.one]; o = {}
    for c in ("predicted", "other1", "other2", "other3"): o[c] = np.sum([common(z.rv.values, z.rv_err.values, z[c].values) for i, z in V[V.source_id.isin(I)].groupby("source_id")], 0); o[c] = o[c] - o[c][0]
    L = o["predicted"]; c = SG[L > L.max() - .5]; print("   stack of the %d eccentric ones of %s Msun that do not decide alone: common s %.1f (%.1f to %.1f), ln L gain at s = 1: %.1f; with the orbits of other stars %s" % (len(I), nm, SG[L.argmax()], c[0], c[-1], L[10], [round(float(o[f"other{q}"][10]), 1) for q in (1, 2, 3)]))
if not quick:
    print("9. two orbits fitted again from epochs of the archive"); T = {3722651565094601600: 4.81, 2436461352756899200: 2.66}
    for i, P in T.items(): ep.fetch([i]); b = ep.load(i); u = o_; t_, s_, c_ = b.t.values, np.sin(b.th.values), np.cos(b.th.values); X = fit.design(b, 1); O.PG = P * np.linspace(.94, 1.06, 9); r = O.prof(t_, s_, c_, b.w.values, b.s.values, X, .05, d.set_index("source_id").parallax_corrected[i]); m = d.set_index("source_id").loc[i]; print("   %d: P %.2f yr, e %.2f, pull %.2f (published %.2f, %.2f, %.2f)" % (i, r["P"], r["e"], r["A"], m.period / 365.25, m.eccentricity, m.gamma))
    print("10. barium in the hosts, GALAH DR4 (Data Central)"); I = d.source_id[d.m2.between(.95, 2.5)].tolist(); f = pd.read_csv(H + "galah_field.csv.gz"); T = f[["teff", "logg", "fe_h"]].values / [150, .2, .1]; D = []
    for k in range(5):
        try: r = pd.read_csv(io.StringIO(requests.post("https://datacentral.org.au/vo/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY="select gaiadr3_source_id, teff, logg, fe_h, ba_fe, e_ba_fe from galah_dr4.mainstartable where flag_sp = 0 and flag_ba_fe = 0 and gaiadr3_source_id in (%s)" % ",".join(map(str, I))), timeout=600).text)); r["ba_fe"]; break
        except Exception: time.sleep(15)
    for x in r.itertuples(): j = np.argsort(((T - np.array([x.teff / 150, x.logg / .2, x.fe_h / .1]))**2).sum(1))[:200]; b = f.ba_fe.values[j]; D.append(x.ba_fe - np.median(b)); m = d.set_index("source_id").loc[x.gaiadr3_source_id]; print("   %d (%.2f Msun): [Ba/Fe] %+.2f, minus the median of 200 similar field dwarfs %+.2f (scatter of these %.2f)" % (x.gaiadr3_source_id, m.m2, x.ba_fe, D[-1], 1.4826 * np.median(np.abs(b - np.median(b)))))
    print("   mean difference %+.2f +- %.2f" % (np.mean(D), np.std(D, ddof=1) / len(D)**.5))
