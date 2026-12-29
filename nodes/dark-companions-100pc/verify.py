"""Re-derive the headline numbers of the dark companion census. About 3 minutes; needs numpy, scipy, pandas, pyarrow, numba, requests.
Part 1 refits eight stars from the public Gaia DR4 epochs. Parts 2 to 7 recompute the rates and limits from the tables of the package."""
import os, sys, numpy as np, pandas as pd
from scipy.stats import chi2, poisson
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); import gdr4.epochs as ep, orbfit as O; ep.CACHE = H + "/cache"; from gdr4 import fit
NF = 57598; g = np.random.default_rng(1); pois = lambda k: (chi2.ppf(.025, 2 * k) / 2 if k else 0., chi2.ppf(.975, 2 * k + 2) / 2)
if "tables" not in sys.argv:
    print("1. orbits from the raw epochs"); T = [("Gaia BH3 (control)", 4318465066420528000, 1.7, .81), ("HD 165353 (control)", 6706374111666408960, 12.9, .85), ("TYC 9275-2251-1", 5814431415723089792, 12., .72), ("HD 110314", 1522039450816350336, 14.7, 1.01), ("HD 15249", 4633684295458208128, 13.3, .87), ("TYC 9206-1945-1", 5219699838168437504, 9.9, 1.18), ("DR4 4077255953522605824", 4077255953522605824, 13., .89), ("DR4 5267151117889973504", 5267151117889973504, 18., .6)]; ep.fetch([t[1] for t in T])
    for n, s, p, M in T: b = ep.load(s); o = O.prof(b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values, fit.design(b, 1), .012, p); print("   %-20s %3d transits, P %.2f yr, e %.2f, parallax %.2f, A %.2f (at least %.2f): dark companion %.2f Msun for a host of %.2f" % (n, o["n"], o["P"], o["e"], o["plxo"], o["A"], o["Amin"], O.m2dark(o["A"], M), M))
d = pd.read_csv(H + "/orbits.csv"); m = pd.read_csv(H + "/injections.csv.gz"); m["ok"] = m.sel & (m.n >= 25) & (m.jit < .5) & (m.e < .93) & (m.red < 2); d["ok"] = True
print("2. within 100 pc:", NF, "FGK dwarfs,", len(d), "good orbits,", (d.Amin > 1).sum(), "black holes"); B = m[m.kind == "bh"]; hit = B.ok & (B.Amin > 1)
for a, b in ((5, 10), (10, 20), (20, 40), (40, 100), (5, 50)): e = hit[B.P0.between(a, b)].mean(); print("   black holes %3d to %3d yr: found %.0f%% of injected, limit %.1e per star (95%%)" % (a, b, 100 * e, 3 / NF / e))
a = pd.read_csv(H + "/injections_allsky.csv.gz"); f = pd.read_csv(H + "/accelerating_allsky.csv.gz"); q = (f.n >= 25) & (f.jit < .5) & (f.e < .93) & (f.red < 2); real = 1 - ((f.jit >= .5) | (f.red >= 2) | (f.n < 25)).mean(); W = 73237 * 614.4; w = a.p_dpac * a.found * len(f) / 24527 * real
print("   all sky: %d accelerating stars fitted, %d pass quality, %d have A_min > 1; %.1f million parent stars" % (len(f), q.sum(), (q & (f.Amin > 1)).sum(), W / 1e6)); K = 12 / np.log10(2000 / 100) / W; print("   black holes published at 100 to 2,000 d among the same parents: 12, or %.1e per star and decade; at 5 to 12.1 yr: 6, or %.1e" % (K, 6 / np.log10(12.1 / 5) / W))
for lo, hi in ((5, 100), (5, 12), (12, 25), (25, 50), (50, 100), (12, 50)): e = w[a.P0.between(lo, hi)].mean(); L = 3 / W / e; print("   %3d to %3d yr: efficiency %.4f, limit %.1e per star, %.1e per decade = %.0f times the density at 100 to 2,000 d" % (lo, hi, e, L, L / np.log10(hi / lo), L / np.log10(hi / lo) / K))
x = np.geomspace(5, 100, 40); eP = np.array([w[np.abs(np.log(a.P0 / y)) < .25].mean() for y in x]); y0 = np.log10(np.array([100, 2000]) / 365.25); y = np.linspace(*y0, 50)
for k in (0, .36, .7): print("   expected detections if the published density continues with slope k = %.2f: %.2f" % (k, 12 * np.trapezoid(x**k * eP, np.log10(x)) / np.trapezoid(10 ** (k * y), y)))
Z = m[m.kind == "ns"]; Z = Z[Z.M2.between(1.3, 2.2) & Z.P0.between(5, 50)]; e = (Z.ok & (Z.A > .7) & (Z.Amin > .6)).mean(); s = d[(d.A > .7) & (d.Amin > .6)]; print("3. A > 0.7 and A_min > 0.6 (efficiency %.2f for 1.3 to 2.2 Msun at 5 to 50 yr):" % e, s.source_id.tolist())
I = (8**-1.3 - 20**-1.3) / (.6**-1.3 - 1.3**-1.3)
for k in (1, 2): lo, hi = pois(k); print("   %d neutron stars: %.1e per star (%.0e to %.0e), or %.2f%% (%.2f to %.2f) of all stars of 8 to 20 Msun" % (k, k / NF / e, lo / NF / e, hi / NF / e, *[100 * z / NF / e / I for z in (k, lo, hi)]))
c = d[d.p_dark_rate.notna()]; print("4. white dwarfs, weighted by the probability of being dark and 1/efficiency")
for M0, M1 in ((.5, .85), (.85, 1.2)):
    for p, q_ in ((3, 5), (5, 10), (10, 20), (3, 20)): z = c[c.M2_if_dark.between(M0, M1) & c.P.between(p, q_)]; v = (z.p_dark_rate / z.efficiency).values; r = [v[g.integers(len(v), size=g.poisson(len(v)))].sum() for _ in range(2000)]; print("   %.2f to %.2f Msun, %2d to %2d yr: %.1f stars, %.1e +- %.1e per star and decade" % (M0, M1, p, q_, z.p_dark_rate.sum(), *[t / NF / np.log10(q_ / p) for t in (v.sum(), np.std(r))]))
print("   the same with the family light test (versions A | B; p_dark_A, p_dark_B), and split by the mass of the host; stars without usable photometry keep the old weight"); NC = 49352 / 60954 * NF  # parents with hosts below 1.05 Msun
for nm, h0, h1, n_ in (("all hosts", 0, 9, NF), ("hosts below 1.05 Msun", 0, 1.05, NC), ("hosts above 1.05 Msun", 1.05, 9, NF - NC)):
    for M0, M1 in ((.5, .85), (.55, .85), (.85, 1.2)):
        z = c[c.M2_if_dark.between(M0, M1) & c.P.between(3, 20) & c.M1.between(h0, h1)]; o = []
        for k in ("p_dark_rate", "p_dark_A", "p_dark_B"): v = (z[k].fillna(z.p_dark_rate) / z.efficiency).values; r = np.percentile([v[g.integers(len(v), size=g.poisson(len(v)))].sum() for _ in range(2000)], [2.5, 97.5]); o.append("%.1f stars, 1 in %.0f (%.0f to %.0f)" % (z[k].fillna(z.p_dark_rate).sum(), n_ / max(v.sum(), .5), n_ / max(r[1], .5), n_ / max(r[0], .5)))
        print("   %-22s %.2f to %.2f Msun: old test %s | A %s | B %s" % (nm, M0, M1, *o))
z = c[c.M2_if_dark.between(.5, .85) & c.P.between(3, 20) & c.p_dark_A.notna()]; print("   mean eccentricity, weighted by the new probabilities (A | B): hosts below 1.05 Msun %.2f | %.2f, above %.2f | %.2f" % tuple(np.average(y.e, weights=y[k]) for y in (z[z.M1 < 1.05], z[z.M1 >= 1.05]) for k in ("p_dark_A", "p_dark_B")))
z = c[c.M2_if_dark.between(.5, .85) & (c.M1 < 1.05)]
for p, q_ in ((3, 5), (5, 10), (10, 20)): y = z[z.P.between(p, q_)]; print("   hosts below 1.05 Msun, 0.50 to 0.85 Msun, %2d to %2d yr, per star and decade:" % (p, q_), " | ".join("%.1e +- %.1e" % (v.sum() / NC / np.log10(q_ / p), (v**2).sum()**.5 / NC / np.log10(q_ / p)) for v in ((y[k].fillna(y.p_dark_rate) / y.efficiency).values for k in ("p_dark_A", "p_dark_B"))))
print("4b. check of the completeness with real binaries (spectroscopic orbits of the SB9 catalogue, companion below 0.6 of the host for a mean tilt; planted = the published orbit put on the star's own scans 9 times)"); Y = pd.read_csv(H + "/real_binaries.csv"); Y4 = Y[Y.period_yr.between(4, 30)]
for lo, hi in ((0, .6), (.6, 9)): y = Y4[Y4.mass_ratio_mean_tilt.between(lo, hi)]; print("   companion / host %.1f to %.1f, 4 to 30 yr: %d stars, measured %d, expected from planted ones of like orbit %.1f" % (lo, hi, len(y), y.measured.sum(), y.similar_measured.sum()))
Y = Y[Y.planted_measured.notna()]; FX = np.linspace(.02, 1.6, 159)
def pbin(p):     # exact distribution of a sum of unequal chances
    o = np.ones(1)
    for x in p: o = np.convolve(o, [1 - x, x])
    return o
POST = {}
for lo, hi in ((4, 10), (10, 40)):
    y = Y[Y.period_yr.between(lo, hi)]; k = int(y.measured.sum()); q = (9 * y.planted_measured.values + .2) / 9.4; L = np.array([pbin(np.minimum(q * x, .999))[k] for x in FX]); L /= L.sum(); POST[lo] = L; c_ = np.cumsum(L)
    print("   %2d to %2d yr: %d stars, measured %d, planted %.1f (in real noise of quiet stars %.1f, with the scatter of the binary itself %.1f); chance of so few %.3f; completeness times %.2f (95%% %.2f to %.2f)" % (lo, hi, len(y), k, y.planted_measured.sum(), y.planted_in_real_noise_measured.sum(), y.planted_own_scatter_measured.sum(), pbin(q)[:k + 1].sum(), FX[L.argmax()], *np.interp([.025, .975], c_, FX)))
F_ = FX[POST[10].argmax()]; Fr = g.choice(FX, 4000, p=POST[10]); print("   corrected with it: hosts below 1.05 Msun, 0.50 to 0.85 Msun (A | B)"); z = c[c.M2_if_dark.between(.5, .85) & (c.M1 < 1.05)]
for lo, hi in ((10, 20), (3, 20)):
    o = []
    for k in ("p_dark_A", "p_dark_B"):
        y = z[z.P.between(lo, hi)]; v = (y[k].fillna(y.p_dark_rate) / y.efficiency).values; far = (y.P > 10).values; r = []
        for f_ in Fr: i = g.integers(len(v), size=g.poisson(len(v))); r.append((v[i] / np.where(far[i], f_, 1)).sum())
        w_ = NC * np.log10(hi / lo); b_ = (v / np.where(far, F_, 1)).sum(); lo_, hi_ = np.percentile(r, [2.5, 97.5]); o.append("%.1e (%.1e to %.1e) per star and decade, 1 star in %.0f (%.0f to %.0f)" % (b_ / w_, lo_ / w_, hi_ / w_, NC / b_, NC / hi_, NC / lo_))
    print("      %2d to %2d yr: %s" % (lo, hi, " | ".join(o)))
print("5. light of the companions once called dark"); T = pd.read_csv(H + "/orbits_200pc.csv"); u = pd.concat([d, T]); u = u[u.dark & u.P.between(3, 30) & u.K_light.notna()]
for lo, hi in ((.55, .7), (.7, .85), (.85, 1.2), (1.2, 2.3)): z = u[u.M2_if_dark.between(lo, hi)]; x = z[["K_light", "K_light_B"]].clip(-.3, .3); print("   %.2f to %.2f Msun: %3d stars, extra light in Ks %+.3f +- %.3f mag | %+.3f +- %.3f; mean probability of being dark %.2f | %.2f" % (lo, hi, len(z), *[t for k in x for t in (x[k].mean(), x[k].std() / len(x)**.5)], z.p_dark_A.mean(), z.p_dark_B.mean()))
S = pd.read_csv(H + "/heavy_light.csv.gz"); D = pd.read_csv(H + "/dwarfs.csv"); X = lambda s: np.c_[(s.BP - s.RP - .42 * s.A0.clip(0)) / .03, (s.G + 5 * np.log10(s.parallax) - 10 - .83 * s.A0.clip(0)) / .25, s.A0.clip(0) / .15]; mg = lambda b, m_: np.interp(m_, D.mass, D[b])
print("   star by star: G - Ks against the 60 most similar quiet stars; lightest white dwarf that gives the measured pull with the help of a red dwarf, and the light of that dwarf")
for nm, s in S.groupby("star", sort=False):
    s0, q = s.iloc[:1], s.iloc[1:]; M1, A = s0.M1.iloc[0], s0.A.iloc[0]; x = np.c_[np.ones(len(q)), X(q) - X(s0)]; y = (q.G - q.Ks).values; k = np.isfinite(y)
    for _ in range(2): p_ = np.linalg.lstsq(x[k], y[k], rcond=None)[0]; z = y - x @ p_; k = np.isfinite(z) & (np.abs(z) < 3 * 1.48 * np.nanmedian(np.abs(z[k])))
    m_ = np.linspace(.09, .95 * M1, 200); l = 10**(-.4 * (mg("G", m_) - mg("G", M1))); o = []
    for W_ in np.arange(.45, 1.45, .05):
        v = ((W_ + m_) / (M1 + W_ + m_) - l / (1 + l)) * (M1 + W_ + m_)**(1 / 3)
        if v.max() >= A: r_ = m_[np.argmax(v >= A)]; o.append("%.2f with %.2f (+%.3f)" % (W_, r_, 2.5 * np.log10((1 + 10**(-.4 * (mg("Ks", r_) - mg("Ks", M1)))) / (1 + 10**(-.4 * (mg("G", r_) - mg("G", M1)))))))
    print("   %-24s extra light %+.3f +- %.3f mag; pull %.2f; white dwarf + red dwarf: %s" % (nm, s0.G.iloc[0] - s0.Ks.iloc[0] - p_[0], z[k].std(), A, ", ".join(o[:2])))
print("6. extension to 200 pc: DR4 orbits with P > 4 yr and A > 0.30 among 395,184 more FGK dwarfs, refitted from the raw epochs; completeness 0.85 from the white dwarfs below"); N2, C2 = 395184, .85
b = pd.read_csv(H + "/injections_200pc.csv.gz"); D1 = d[d.dark & d.P.between(5, 20)]; edges = [.45, .55, .7, .85, 1.2, 1.4, 2.3, 5]; lab = ["%.2f to %.2f" % x for x in zip(edges[:-1], edges[1:])]; cnt = lambda q, m: pd.cut(q[m], edges, labels=lab).value_counts(sort=False).values; Z = T[T.dark & T.P.between(5, 20)]; Zc = Z[Z.dlnL_curvature > 15]
for l, x, y, z_ in zip(lab, cnt(D1, "M2_if_dark"), cnt(Zc, "M2_if_dark"), cnt(Z, "M2_if_dark")): print("   dark companions of %s Msun at 5 to 20 yr: %2d within 100 pc, scaled by volume %3.0f; found at 100 to 200 pc %3d (%3d without the curvature cut)" % (l, x, x * N2 / NF, y, z_))
for l, lo, hi in zip(lab[:-1], edges, edges[1:]): f_ = lambda q, k, o: q[k][q.P.between(5, 20) & (q.dlnL_curvature > 15) & q.M2_if_dark.between(lo, hi) & (q.dark | (not o))].sum(); print("   sum of the new probabilities (A | B), %s Msun: within 100 pc %.1f | %.1f, at 100 to 200 pc %.1f | %.1f, of these in the old list %.1f | %.1f" % (l, *[f_(q, k, o) for q, o in ((d, False), (T, False), (T, True)) for k in ("p_dark_A", "p_dark_B")]))
b["det"] = (b.dl > 15) & (b.jit < .5) & (b.e < .93) & (b.red < 2) & ((b.Amin / b.A > .8) & (b.A < 1.1) | (b.Amin > 1)); a1 = m[m.kind.isin(["wd", "ns", "bh"])]; a1 = a1.assign(det=a1.ok & ((a1.Amin / a1.A > .8) & (a1.A < 1.1) | (a1.Amin > 1))); W = {}
for nm, lo, hi, ks in (("neutron stars, 1.25 to 2.3 Msun", 1.25, 2.3, (1, 4)), ("mass gap, 2.3 to 5 Msun", 2.3, 5, (0,))):
    e1, e2 = (q.det[q.P0.between(5, 20) & q.M2.between(lo, hi)].mean() for q in (a1, b)); w1, w2 = NF * e1, N2 * C2 * e2; W[nm[0]] = w1, w2; print("   %s: efficiency %.2f and %.2f x %.1f, effective stars %.0f + %.0f" % (nm, e1, e2, C2, w1, w2))
    for k in ks: l_, h_ = pois(k) if k else (0, 3.); print("      %d found: %.2f per 100,000 (95%%: %.2f to %.2f); chance that all lie within 100 pc %.3f" % (k, *[1e5 * x / (w1 + w2) for x in (k, l_, h_)], (w1 / (w1 + w2))**k))
print("   the same with the completeness of real binaries: beyond 10 yr times %.2f, except for companions with A_min > 1, which do not need the cut A_min / A > 0.8" % F_); WC = {}
for nm, lo, hi, ks in (("neutron stars", 1.25, 2.3, (1, 4)), ("mass gap", 2.3, 5, (0,))):
    U = []
    for q in (a1, b): k = q[q.P0.between(5, 20) & q.M2.between(lo, hi)]; cut = k.det & ~(k.Amin > 1) & (k.P0 > 10); U.append(((k.det & ~cut).mean(), cut.mean()))
    we = lambda f_: (NF * (U[0][0] + U[0][1] * f_), N2 * C2 * (U[1][0] + U[1][1] * f_)); WC[nm[0]] = we(F_); tot = sum(we(Fr)); print("   %s: effective stars %.0f (95%% %.0f to %.0f)" % (nm, sum(we(F_)), *np.percentile(tot, [2.5, 97.5])))
    for k in ks: lo_, hi_ = pois(k) if k else (0, 3.); print("      %d found: %.2f per 100,000 (95%% %.2f to %.2f with the best factor, %.2f to %.2f at its extremes)" % (k, 1e5 * k / sum(we(F_)), *[1e5 * x_ / sum(we(F_)) for x_ in (lo_, hi_)], 1e5 * lo_ / sum(we(np.interp(.975, np.cumsum(POST[10]), FX))), 1e5 * hi_ / sum(we(np.interp(.025, np.cumsum(POST[10]), FX)))))
W["n"] = WC["n"]     # from here on the corrected numbers
w1, w2 = W["n"]; z = g.uniform(-1, 1, (400000, 3)); r = np.linalg.norm(z, axis=1); z = z[r < 1]; V = lambda R: 4 / 3 * np.pi * R**3 * np.exp(-np.abs(z[:, 2]) * R / .3).mean(); V1, V2 = V(.1), V(.2) - V(.1); n_ = 119 * np.exp(g.normal(size=100000) * .33); al = g.normal(-.75, .35, 100000); I_ = lambda p, x, y: (y**(p + 1) - x**(p + 1)) / (p + 1); P5, P20 = 5 * 365.25, 20 * 365.25; print("   DR3 neutron stars (Shariat et al. 2026: 119 per kpc3 at 100 to 1,600 d, slope -0.75 in P): %.1f binaries in these volumes, %.1f per 100,000 of these stars" % (119 * (V1 + V2), 1e5 * 119 * (V1 + V2) / (NF + N2)))
for nm, q in (("same slope", None), ("flat", 0.), ("slope 0.5", .5), ("slope 1", 1.)): t = (I_(al, P5, P20) if q is None else 1600**(al - q) * I_(q, P5, P20)) / I_(al, 100, 1600); x = n_ * t * (V1 * w1 / NF + V2 * w2 / N2); print("      beyond 1,600 d %-10s: %.1f per 100,000 at 5 to 20 yr, expected detections %.1f (68%% %.1f to %.1f); chance of at most 1: %.3f, at most 4: %.3f, at least 4: %.3f" % (nm, 1e5 * np.median(n_ * t) * (V1 + V2) / (NF + N2), np.median(x), *np.percentile(x, [16, 84]), poisson.cdf(1, x).mean(), poisson.cdf(4, x).mean(), poisson.sf(3, x).mean()))
if "tables" not in sys.argv:
    import requests, io, time; Q = "select n.source_id, n.solution_type, n.period, n.eccentricity, n.parallax, n.significance, n.semi_major_axis as a0, n.a_thiele_innes as a, n.b_thiele_innes as b, n.f_thiele_innes as f, n.g_thiele_innes as g, s.parallax as plx, s.phot_g_mean_mag as gmag from gaiadr4.nss_two_body_orbit as n join gaiadr4.gaia_source as s on n.source_id = s.source_id where n.period > 1461 and n.period < 8035 and n.significance > 4 and n.parallax > 5 and n.parallax < 10 and s.phot_g_mean_mag < 16"
    for k in range(20):
        try: x = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=Q), timeout=300).text; q = pd.read_csv(io.StringIO(x)); q["period"]; break
        except Exception: time.sleep(20 + 10 * k)
    MG = q.gmag + 5 * np.log10(q.parallax / 100); q = q[MG.between(3, 8.2)]; U = (q.a**2 + q.b**2 + q.f**2 + q.g**2) / 2; w = q.a * q.g - q.b * q.f; q["A"] = q.a0.fillna(np.sqrt(U + np.sqrt(np.maximum(U**2 - w**2, 0)))) / q.parallax / (q.period / 365.25)**(2 / 3); q = q.sort_values("A").drop_duplicates("source_id", keep="last"); h = q[q.A > .7]
    print("   check without my fits, DR4 orbits of 4 to 22 yr, significance > 4, 100 to 200 pc: %d stars (%d without a parallax in gaia_source), with A > 0.70 (1.2 Msun beside 1.0 Msun): %d" % (len(q), q.plx.isna().sum(), len(h)), [(int(r.source_id), round(r.A, 2), int(r.source_id) in set(T.source_id[T.dark])) for r in h.itertuples()])
print("7. kicks"); n = 400000; gs = lambda k, sg: sg * np.linalg.norm(g.standard_normal((k, 3)), axis=1); slow = lambda k: np.exp(1.87 + .55 * g.standard_normal(k)); mix = lambda k: np.where(g.random(k) < .1, slow(k), gs(k, 119.))
def surv(P0, kick, Mc, M2=1., Mn=1.4): M = Mc + M2; a = (M * P0**2)**(1 / 3); v = 29.785 * np.sqrt(M / a); u_ = g.standard_normal((n, 3)); u_ *= (kick(n) / np.linalg.norm(u_, axis=1))[:, None]; x = 2 / a - ((v + u_[:, 0])**2 + u_[:, 1]**2 + u_[:, 2]**2) / 29.785**2 / (Mn + M2); P = np.where(x > 0, np.abs(x)**-1.5 / np.sqrt(Mn + M2), np.inf); return ((P > 5) & (P < 20)).mean()
for nm, k in (("265 km/s for all", lambda k: gs(k, 265.)), ("10% slow (median 6.5 km/s), rest like pulsars (mode near 170 km/s)", mix)): B_ = max(surv(P0, k, Mc) for P0 in (.3, 1, 2, 3, 5, 8, 12) for Mc in (1.8, 2.5, 3., 5.)); print("   neutron stars, %s: at best %.4f keep an orbit of 5 to 20 yr; %.1f detections if every progenitor had such a companion, one detection needs a share of %.4f" % (nm, B_, B_ * I * (w1 + w2), 1 / (B_ * I * (w1 + w2))))

