"""Re-derive the headline numbers of the dark companion census. About 3 minutes; needs numpy, scipy, pandas, pyarrow, numba, requests.
Part 1 refits five stars from the public Gaia DR4 epochs. Parts 2 to 5 recompute the rates and limits from the tables of the package."""
import os, sys, numpy as np, pandas as pd
from scipy.stats import chi2, poisson
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); import gdr4.epochs as ep, orbfit as O; ep.CACHE = H + "/cache"; from gdr4 import fit
NF = 57413; g = np.random.default_rng(1); pois = lambda k: (chi2.ppf(.025, 2 * k) / 2 if k else 0., chi2.ppf(.975, 2 * k + 2) / 2)
if "tables" not in sys.argv:
    print("1. orbits from the raw epochs"); T = [("Gaia BH3 (control)", 4318465066420528000, 1.7, .81), ("HD 165353 (control)", 6706374111666408960, 12.9, .85), ("TYC 9275-2251-1", 5814431415723089792, 12., .72), ("HD 110314", 1522039450816350336, 14.7, 1.01), ("HD 15249", 4633684295458208128, 13.3, .87)]; ep.fetch([t[1] for t in T])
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
def test(e, h, wl, wh, n):
    st = lambda h: (e * wh * h).sum() / (wh * h).sum() - (e * wl * ~h).sum() / (wl * ~h).sum(); o = st(h); return o, (1 + sum(st(g.permutation(h)) >= o for _ in range(n))) / (n + 1)
def matched(u, keys, n=20000):
    g_ = u.groupby(keys).ngroup().values if keys else np.zeros(len(u), int); h = (u.m2 >= .95).values; e = u.e.values.copy(); I = [np.flatnonzero(g_ == k) for k in np.unique(g_)]; c = 0
    for i in I: e[i] -= e[i].mean()
    o = e[h].mean()
    for _ in range(n):
        x = h.copy()
        for i in I: x[i] = h[g.permutation(i)]
        c += e[x].mean() >= o
    return (c + 1) / (n + 1)
print("5. eccentricity against companion mass, held-out DPAC orbits, 100 to 250 pc"); D = pd.read_csv(H + "/heldout.csv.gz"); L_ = D[~D.dark]; D = D[D.dark]; D["pb"] = pd.cut(D.P, [0, 2.5, 3, 3.5, 4.5, 50], labels=False)
for a, b in ((.45, .5), (.5, .55), (.55, .65), (.65, .8), (.8, .95), (.95, 1.1), (1.1, 2)): q = D[D.m2.between(a, b)]; y = L_[L_.m2.between(a, b)]; print("   %.2f to %.2f Msun: %3d dark, mean e %.2f +- %.2f, share below 0.15: %.2f | %3d luminous, mean e %.2f" % (a, b, len(q), q.e.mean(), q.e.std() / len(q)**.5, (q.e < .15).mean(), len(y), y.e.mean()))
for lo, nm in ((.45, "rule set before the test"), (.55, "light bin without red dwarfs, chosen afterwards")):
    u = D[D.m2.between(lo, .8) | D.m2.between(.95, 2)].copy(); u["mb"] = pd.qcut(u.m1, 3, labels=False); h = u.m2 >= .95; print("   %s: %.2f to 0.80 against 0.95 to 2.0: %d and %d, mean e %.2f and %.2f; p = %.5f, matched in period %.5f, in period and host mass %.5f" % (nm, lo, (~h).sum(), h.sum(), u.e[~h].mean(), u.e[h].mean(), matched(u, []), matched(u, ["pb"]), matched(u, ["pb", "mb"])))
z = d[d.dark & d.P.between(3, 30) & (d.M2_if_dark.between(.45, .8) | d.M2_if_dark.between(.95, 2))]; h = (z.M2_if_dark >= .95).values; o = test(z.e.values, h, 1 / z.efficiency.values, 1 / z.efficiency.values, 20000); print("   100 pc: %d and %d, mean e %.2f and %.2f, p = %.4f" % ((~h).sum(), h.sum(), z.e[~h].mean(), z.e[h].mean(), o[1]))
