"""Re-derive the headline numbers. Parts 1 to 5 use the tables of this package (every star, every injected orbit). Part 6 downloads the Gaia DR4 epochs of all 106 strong pairs and of 60 stars without an orbit and searches them again from nothing; part 7 downloads the Montreal cooling tables and fits masses again. About 20 minutes; `verify.py quick` stops after part 5.
Needs numpy, scipy, pandas, pyarrow, numba, requests."""
import os, sys, io, tarfile, numpy as np, pandas as pd
from scipy.stats import beta, gamma, poisson, ks_2samp
H = os.path.dirname(os.path.abspath(__file__)) + "/"; sys.path[:0] = [H + "lib"]; g = np.random.default_rng(1)
s = pd.read_csv(H + "stars.csv.gz"); I = pd.read_csv(H + "injections.csv.gz"); c = pd.read_csv(H + "ordinary_dwarfs.csv"); m = pd.read_csv(H + "masses.csv"); w = pd.read_csv(H + "resolved_pairs.csv")
sma = lambda P: (1.24 * P**2)**(1 / 3)
def accept(z, P, e, a0, plx, x2, G): a = sma(P); A = a0 / plx / P**(2 / 3); return ((z > 14) & (e < .8) | (z > 22) & (e < .92)) & (x2 < np.where(a > 1, 1e4, np.where(G > 14, 5, 10))) & (A > .1) & (A < .75) & (plx > 0)
s["ok"] = accept(s.z, s.P, s.e, s.a0, s.parallax_orbit, s.chi2, s.g); I["ok"] = accept(I.z, I.P, I.e, I.a0, I.plx, I.x2, I.g); I["am"] = sma(I.P)
print("0. %d white dwarfs, %d accepted orbits; the rule applied again agrees for %d of %d" % (len(s), s.accepted.sum(), (s.ok == s.accepted).sum(), len(s)))
def expect(q, E, zc=0):
    """number of pairs per bin of fitted separation for a density of 1% per factor 10 at all separations"""
    T = np.r_[.05, E, 10., 16.]; x = 0
    for t, n in q.tag.value_counts().items(): i = I[(I.tag == t) & (I.ei < .9)]; j = np.digitize(i.ai, T) - 1; k = np.digitize(i.am, E) - 1; o = i.ok & (i.z > zc); f = np.array([[((j == a) & o & (k == b)).sum() for b in range(len(E) - 1)] for a in range(len(T) - 1)]) / np.bincount(j, minlength=len(T) - 1)[:, None]; x = x + n * (.01 * np.log10(T[1:] / T[:-1])) @ f
    return x
gam = lambda n, x: g.gamma(n + .5, size=2000000) / x
WN, WS = 53, 4956      # resolved pairs of 240 to 1,500 AU around the held-out stars, and stars near enough to see them
E = np.array([.1, .2, .35, .6, .8, 1.25, 2., 2.8, 4., 7.]); SE = (c.e > .15).mean()
print("1. frozen tests on the held-out samples")
for veto in (0, 1):
    q = s[s["sample"] != "main"]; p = q[q.accepted & ~q.infrared_excess]; p = p[~((p.a < .6) & (p.two_image_ratio < 1.2))] if veto else p; n = np.histogram(p.a, E)[0]; x = expect(q, E); v = p[p.a.between(.6, 2.8)]; k = (v.e < .1).sum(); r = gam(n[4:7].sum(), x[4:7].sum())
    print("   %s: %d stars; 0.1 to 0.6 AU %d pairs, %.2f%%; 0.8 to 2.8 AU %d pairs, %.2f%%; 2.8 to 7 AU %d pairs, %.2f%%" % ("with the two-image veto" if veto else "as frozen", len(q), n[:3].sum(), n[:3].sum() / x[:3].sum(), n[4:7].sum(), n[4:7].sum() / x[4:7].sum(), n[7:].sum(), n[7:].sum() / x[7:].sum()))
    if not veto:
        y = 0
        for t, nn in q.tag.value_counts().items(): i = I[(I.tag == t) & (I.ei < .9) & I.ai.between(.6, 2.8)]; y += nn * np.log10(2.8 / .6) * (i.ok & (i.e > .15)).mean() / (i.ei > .15).mean() * SE
        print("   test 1, circular: %d of %d below 0.10, 95%% lower limit %.2f (needed 0.50)" % (k, len(v), beta.ppf(.05, k, len(v) - k + 1))); f = gam(WN, WS * np.log10(1500 / 240)); print("   test 2, untouched pairs: %d with e > 0.15, expected %.1f, p %.1e" % ((v.e > .15).sum(), f.mean() * y, poisson.cdf((v.e > .15).sum(), f[:200000] * y).mean()))
    print("   test 3, valley: p %.0e (2 million draws) against the inner side, %.1e against the resolved pairs" % ((r >= gam(n[:3].sum(), x[:3].sum())).mean(), (r >= 100 * gam(WN, WS * np.log10(1500 / 240))).mean()))
print("2. weak orbits below 0.6 AU against the injections"); d = s[s.accepted & ~s.infrared_excess & s.a.between(.1, .6)]; i = I[I.ok & I.am.between(.1, .6) & I.ai.between(.08, .75)]; W = i.tag.map(s.tag.value_counts() / I.tag.value_counts()); sc = (d.z > 40).sum() / W[i.z > 40].sum(); print("   z below 25: %d found, %.1f expected; %d of them not in the DR4 catalogue. All pairs below 2.8 AU in DR4: %d, same period within 3%%: %d" % ((d.z < 25).sum(), sc * W[i.z < 25].sum(), (d.P_dr4.isna() & (d.z < 25)).sum(), *(lambda y: (len(y), ((y.P_dr4 / y.P - 1).abs() < .03).sum()))(s[s.accepted & ~s.infrared_excess & s.a.between(.1, 2.8) & s.P_dr4.notna()])))
print("3. final numbers: all samples, z > 25, two-image veto"); E = np.array([.1, .2, .35, .6, .85, 1.7, 2.8, 4., 7.]); p = s[s.accepted & ~s.infrared_excess & (s.two_image_ratio > 1.2) & (s.z > 25) & s.a.between(.1, 7)]; n = np.histogram(p.a, E)[0]; x = expect(s, E, 25); print("   %d pairs" % len(p)); R = {}
for lab, a, b in (("0.1 to 0.6", 0, 3), ("0.6 to 0.85", 3, 4), ("0.85 to 2.8", 4, 6), ("2.8 to 7", 6, 8)): k, y = n[a:b].sum(), x[a:b].sum(); R[lab] = gam(k, y); print("   %s AU: %d pairs, %.2f%% per factor 10 (%.2f to %.2f)" % (lab, k, k / y, gamma.ppf(.16, k + .5) / y, gamma.ppf(.84, k + .5) / y))
v = R["0.85 to 2.8"]; print("   inner side over valley %.1f (90%%: %.1f to %.1f); chance of no valley: %.0e against 0.1 to 0.6 AU, %.0e against the resolved pairs (85 around 8,462 stars), %.2f against 2.8 to 7 AU" % (np.median(R["0.1 to 0.6"] / v), *np.quantile(R["0.1 to 0.6"] / v, [.05, .95]), (v >= R["0.1 to 0.6"]).mean(), (v >= 100 * gam(85, 8462 * np.log10(1500 / 240))).mean(), (v >= R["2.8 to 7"]).mean()))
print("4. eccentricities, z > 70")
for lo, hi in ((.1, .6), (.6, 2.8), (2.8, 4)): q = p[(p.z > 70) & p.a.between(lo, hi)]; print("   %.1f to %.1f AU: below 0.1 in %d of %d, median %.3f, above 0.3 in %d" % (lo, hi, (q.e < .1).sum(), len(q), q.e.median(), (q.e > .3).sum()))
q = c[c.z > 70]; print("   ordinary dwarfs at 0.6 to 2.8 AU: below 0.1 in %d of %d, median %.2f" % ((q.e < .1).sum(), len(q), q.e.median())); i = I[I.ok & (I.z > 70) & I.am.between(.1, .6)]; print("   injected circles with z > 70 that come out above 0.3: %.1f%%; with z 25 to 40: %.0f%%" % (100 * (i.e[i.ei < .05] > .3).mean(), 100 * (lambda y: (y.e[y.ei < .05] > .3).mean())(I[I.ok & I.z.between(25, 40) & I.am.between(.1, .6)])))
print("5. masses"); q = m[m.p_stable.notna() & (m.a < 2.85)]; st = (q.p_stable < .05) & (q.younger > q.stable_transfer_core.fillna(.5)); al = q.alpha_lambda_95lo > 1; W = w[(w.c1 < 25) & (w.c2 < 25) & w.m1.between(.25, 1.29) & w.m2.between(.25, 1.29)]
print("   %d pairs below 2.85 AU; younger star %.2f Msun, total %.2f; resolved pairs %.2f (%d), KS p %.0e" % (len(q), q.younger.median(), q.M.median(), (W.m1 + W.m2).median(), len(W), ks_2samp(q.M, W.m1 + W.m2).pvalue)); print("   too heavy for stable transfer from a red giant (95%%): %d; needing alpha lambda above 1 (95%%): %d; both: %d; expected above 1.38 Msun: %.0f, at 95%%: %d" % (st.sum(), al.sum(), (st & al).sum(), q["p_above_1.38"].sum(), (q.M_95lo > 1.38).sum()))
mt = lambda a, m1, m2: 5 / 256 * 299792458.**5 * (a * 1.495978707e11)**4 / (1.32712440018e20**3 * m1 * m2 * (m1 + m2)) / 3.15576e16; print("   shortest merger time by gravitational waves: %.0f Gyr" % min(mt(r.a, r.m_bright, r.m_faint) * (1 - min(r.e, .3)**2)**3.5 for r in q.itertuples()))
if "quick" in sys.argv: sys.exit()
print("6. orbits again from fresh Gaia DR4 epochs"); import gdr4.epochs as ep, search as S; from gdr4 import fit; from concurrent.futures import ThreadPoolExecutor; from multiprocessing import Pool; ep.CACHE = H + "cache/epoch"; os.makedirs(ep.CACHE, exist_ok=True); n0 = s[s.z < 14].sample(60, random_state=2); ids = [int(k) for k in np.r_[p.source_id.values, n0.source_id.values]]
def get(k):
    for _ in range(4):
        try: ep.fetch([k], "EPOCH_ASTROMETRY"); return 1
        except Exception: pass
    return 0
def one(k):
    try: b = ep.load(k); X = np.ascontiguousarray(fit.design(b, 1), float); return dict(source_id=k) | S.search(b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values, X)
    except Exception as x: return dict(source_id=k, err=repr(x)[:80])
with ThreadPoolExecutor(12) as t: print("   downloaded", sum(t.map(get, ids)), "of", len(ids), flush=True)
with Pool(3) as t: r = pd.DataFrame(t.map(one, ids, chunksize=2))
r = r[r.z.notna()].merge(s[["source_id", "z", "P", "e", "a"]], on="source_id", suffixes=("", "_0")); k = r.z_0 > 25; dp = (r.P / r.P_0 - 1).abs(); print("   pairs: %d searched, same period within 3%% %d (below 4 AU: %d of %d), eccentricity within 0.05 for %d" % (k.sum(), (dp[k] < .03).sum(), (dp[k & (r.a < 4)] < .03).sum(), (k & (r.a < 4)).sum(), ((r.e - r.e_0).abs()[k] < .05).sum())); print("   stars without orbit: %d, z above 14 again in %d" % ((~k).sum(), (r.z[~k] > 14).sum()))
print("7. masses again, 24 pairs, fresh cooling tables"); import requests; os.makedirs(H + "cache/cool", exist_ok=True); z = tarfile.open(fileobj=io.BytesIO(requests.get("https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/AllTables.tar.gz", timeout=120).content))
for f in z.getmembers():
    b = os.path.basename(f.name)
    if f.isfile() and b.startswith("Table_"): open(H + "cache/cool/" + b, "wb").write(z.extractfile(f).read())
import masses as M
def fitm(k): r = SimpleNamespace(**m.iloc[k].to_dict()); r.G = r.g; r.A = r.pull; r.eA = r.pull_error; r.eplx = .05; r.source_id = int(m.source_id.iloc[k]); return M.one((r, k))
from types import SimpleNamespace; ix = [int(np.flatnonzero(m.source_id == 5681903877597244032)[0])] + [int(v) for v in np.random.default_rng(4).choice(len(m), 23, replace=False)]
with Pool(3) as t: r = pd.DataFrame(t.map(fitm, ix, chunksize=1))
b = m.iloc[ix].reset_index(drop=True); print("   total mass: median difference %.3f, largest %.3f Msun (typical error %.2f)" % ((r.M - b.M).abs().median(), (r.M - b.M).abs().max(), ((b.M_hi - b.M_lo) / 2).median())); x = r.iloc[0]; print("   5681903877597244032: %.2f (%.2f to %.2f) + %.2f (%.2f to %.2f), total %.2f Msun, light ratio %.2f; a dark 1.4 Msun star would give a pull of %.2f, measured %.3f" % (x.mb, x.mb_lo, x.mb_hi, x.mf, x.mf_lo, x.mf_hi, x.M, x.l, 1.4 / (1.4 + .6)**(2 / 3), b.pull[0]))
