"""Re-derive the numbers of this node. Needs numpy, scipy, pandas, pyarrow, fsspec, aiohttp, requests, numba.
 default (about 10 minutes): rates from the tables, then raw Gaia DR4 epochs of all nitrogen-rich stars with a pair and 150 without are fetched again and searched with lib/wb.py.  --quick: tables only."""
import os, sys, numpy as np, pandas as pd; from scipy.stats import poisson, gamma
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); S = pd.read_csv(H + "/stars.csv.gz"); CL = .16; X = np.linspace(0, 1, 1001)
def share(k, E): L = poisson.pmf(k, E * (1 - (1 - CL) * X)); w = np.cumsum(L) / L.sum(); return [X[np.searchsorted(w, u)] for u in (.025, .16, .5, .84, .975)]
def line(n, m, ctl=lambda s: s.ce_fe <= .3, cut=lambda s: True):
    K = E = 0; T = []
    for t, s in S.groupby("sample"):
        s = s[np.broadcast_to(cut(s), len(s))]; c = s[(s.n_rich == 0) & ctl(s)]; r = s[(s.n_rich == 1) & m(s)]; e = r.exposure.sum() * (c.det.sum() - c.false.sum()) / c.exposure.sum(); K += r.det.sum(); E += e; T.append("%s sample %d of %.1f in %d stars" % (t, r.det.sum(), e, len(r)))
    q = share(K, E); print("  %-34s %s | together %d of %.1f, ratio %.2f (95%% %.2f to %.2f), P(<= found | normal) %.4f, P(>= found | cluster rate) %.1e | escaped share %.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)" % (n, "; ".join(T), K, E, K / E, gamma.ppf(.025, max(K, 1e-9)) / E, gamma.ppf(.975, K + 1) / E, poisson.cdf(K, E), poisson.sf(K - 1, CL * E), q[2], q[1], q[3], q[0], q[4])); return q
print("0. hottest star %.0f K; stars %d" % (S.teff.max(), len(S)))
print("1. pairs found and expected at the rate of normal giants of the same survey"); lo = lambda s: s.ce_fe <= .3; line("cerium above 0.3", lambda s: s.ce_fe > .3); line("cerium up to 0.3", lo); line("new sample only, up to 0.3", lambda s: lo(s) & (s["sample"] == "new")); qh = line("cerium up to 0.3, halo orbits", lo, cut=lambda s: s.vphi < 100); line("cerium up to 0.3, other orbits", lo, cut=lambda s: s.vphi >= 100); line("cerium up to 0.3, aluminium > 0.1", lambda s: lo(s) & (s.al_fe > .1)); line("all nitrogen-rich, all controls", lambda s: True, ctl=lambda s: True)
print("   other limits:"); line("cerium up to 0.2", lambda s: s.ce_fe <= .2, ctl=lambda s: s.ce_fe <= .2); line("cerium up to 0.4", lambda s: s.ce_fe <= .4, ctl=lambda s: s.ce_fe <= .4); line("nitrogen above 0.6", lambda s: lo(s) & (s.n_fe > .6)); line("[Fe/H] < -1", lo, cut=lambda s: s.feh < -1)
F = pd.read_csv(H + "/field_giants.csv.gz"); G = pd.read_csv(H + "/cluster_giants.csv"); g = (G.nr / G.n).mean(); h = F[F.vphi < 100]; f = h.NR.mean()
print("2. halo orbits: %d giants, %d nitrogen-rich with normal cerium, share %.4f; in %d living clusters the mean share is %.2f (all their stars %.2f)" % (len(h), h.NR.sum(), f, len(G), g, G.nr.sum() / G.n.sum()))
print("   share of halo giants born in clusters: %.1f percent if every one escaped, %.1f percent (68%% %.1f to %.1f, 95%% %.1f to %.1f) with the companion count" % (100 * f / g, *[100 * f / g * qh[i] for i in (2, 1, 3, 0, 4)]))
from scipy.spatial import cKDTree
def near(s, c, X, flag, dmax=None, k=8): d, i = cKDTree(X(c)).query(X(s), k=k); ok = np.ones(len(s), bool) if dmax is None else d.mean(1) < dmax; return int(flag(s)[ok].sum()), flag(c)[i].mean(1)[ok].sum(), int(ok.sum())
say = lambda n, e, m: "%d of %.1f in %d, ratio %.2f (95%% %.2f to %.2f)" % (n, e, m, n / e, gamma.ppf(.025, max(n, 1e-9)) / e, gamma.ppf(.975, n + 1) / e)
MG = lambda t: t.G - 5 * np.log10(t.dist_kpc * 100); X1 = lambda t: np.c_[t.G / .4, np.log10(t.dist_kpc) / .08, t.feh / .15, MG(t) / .5, np.log10(t.rvs_transits) / .15]; X2 = lambda t: np.c_[t.logg / .25, t.feh / .25, np.log10(t.sdss_visits) / .15, np.log10(np.maximum(t.sdss_span_d, 1)) / .3]
Z = pd.read_csv(H + "/cluster_velocities.csv.gz"); g1 = S[S.rvs_gof.notna() & (S.rvs_transits > 4)]; g2 = S[(S.sdss_visits >= 2) & (S.sdss_scatter >= 0)]; k1, k2 = Z[Z.survey == "rvs"], Z[Z.survey == "sdss"]; ce = lambda t: t[(t.n_rich == 0) & (t.ce_fe <= .3)]
print("3. velocity scatter: found and expected from the 8 nearest normal giants")
for q in (2, 4, 8): f = lambda t: t.rvs_gof.values > q; print("   RVS gof > %d, M_G > -1.5: living clusters %s | nitrogen-rich, cerium up to 0.3 %s | cerium above 0.3 %s" % (q, *[say(*near(s[MG(s) > -1.5], ce(g1), X1, f, d)) for s, d in ((k1, 1.5), (g1[(g1.n_rich == 1) & (g1.ce_fe <= .3)], None), (g1[(g1.n_rich == 1) & (g1.ce_fe > .3)], None))]))
f = lambda t: t.sdss_scatter.values > 1; print("   SDSS scatter > 1 km/s, log g > 1.3: living clusters %s | nitrogen-rich, cerium up to 0.3 %s | cerium above 0.3 %s" % tuple(say(*near(s[s.logg > 1.3], ce(g2), X2, f, d)) for s, d in ((k2, 1.5), (g2[(g2.n_rich == 1) & (g2.ce_fe <= .3)], None), (g2[(g2.n_rich == 1) & (g2.ce_fe > .3)], None))))
print("   share with RVS gof > 4 at M_G < -2.2: clusters %.2f, normal field giants %.2f (pulsation)" % ((k1[MG(k1) < -2.2].rvs_gof > 4).mean(), (ce(g1)[MG(ce(g1)) < -2.2].rvs_gof > 4).mean()))
r, c = S[(S.n_rich == 1) & (S.ce_fe <= .3)], ce(S); e = 0
for t, s in S.groupby("sample"): a, b = s[(s.n_rich == 1) & (s.ce_fe <= .3)], ce(s); X = lambda t: np.c_[t.G, np.log10(t.dist_kpc) / .2, t.feh / .3, t.logg / .5]; i = cKDTree(X(b)).query(X(a), k=100)[1]; w = (a.exposure.values * ((b.det - b.false).values[i].sum(1) / b.exposure.values[i].sum(1))).sum(); e += w; print("4. %s sample, controls matched in log g too: %d of %.1f; median log g %.2f and %.2f" % (t, a.det.sum(), w, a.logg.median(), b.logg.median()))
print("   both: %d of %.1f, ratio %.2f" % (r.det.sum(), e, r.det.sum() / e))
S["b"] = (S.ruwe.isna() | (S.ruwe > 1.25)).astype(int); print("5. Gaia's own goodness of fit (ruwe above 1.25, or empty because DR4 solved the star as a pair), 8 nearest normal giants")
for n, m in (("cerium above 0.3", S.ce_fe > .3), ("cerium up to 0.3", S.ce_fe <= .3)): print("  ", n, "; ".join("%s sample %s" % (t, say(*near(S[(S.n_rich == 1) & m & (S["sample"] == t)], S[S.n_rich == 0], lambda q: X1(q.assign(rvs_transits=1)), lambda q: q.b.values))) for t in ("first", "new")))
if "--quick" in sys.argv: sys.exit()
rule = lambda d: ((d.T7 > 35) | ((d.To > 45) & ~(((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015)))) & (d.s2 < 2.5) & (d.A < 1.3)
if __name__ == "__main__":
    import wb; r = S[S.n_rich == 1]; q = pd.concat([r[r.det == 1], r[r.det == 0].sample(150, random_state=1)]); E = wb.fetch(q.source_id, H + "/cache", int(os.environ.get("NPROC", 3))); R = pd.DataFrame([dict(tab=t.det, sample=t.sample_, **wb.test(E[t.source_id].assign(s=np.hypot(E[t.source_id].s, .02), bad=False), t.dist_kpc)) for t in q.rename(columns=dict(sample="sample_")).itertuples() if t.source_id in E]); R["now"] = rule(R)
    for n, g in R.groupby("sample"): print("6. raw epochs, %s sample: %d stars; pairs found again %d of %d, others that turn into pairs %d of %d" % (n, len(g), (g.now & (g.tab == 1)).sum(), (g.tab == 1).sum(), (g.now & (g.tab == 0)).sum(), (g.tab == 0).sum()))
