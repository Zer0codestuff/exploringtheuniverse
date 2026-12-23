"""One version of the light test: python run.py A|B. Trains the zero point on the quiet stars, runs the checks with injected light, then the shares of the published GAMS companions."""
import sys, os; os.environ["FEAT"] = sys.argv[1]
import numpy as np, pandas as pd; H = os.path.dirname(os.path.abspath(__file__)) + "/../"; sys.path.insert(0, H + "lib"); import lightfam as F
from sklearn.neighbors import NearestNeighbors
g = np.random.default_rng(6); q = pd.read_csv(H + "quiet_light.csv.gz"); q = q[q.azero_gspphot.notna() & q.mh_gspphot.notna() & (q.azero_gspphot < 2)].sample(frac=1, random_state=4).reset_index(drop=True); n = int(.8 * len(q)); Z = F.Zero(q[:n]); q = q[n:].reset_index(drop=True); q["plx"] = q.parallax
d = pd.read_csv(H + "gams_light.csv.gz"); d["A"] = d.gamma; d["sA"] = d.gamma * np.hypot(.04, d.sigma_amrf / d.amrf); d["M1"] = d.m1; d["plx"] = d.parallax_corrected
def usable(d): m, e = F.clean(d); return np.isfinite(m[:, :3]).all(1) & (np.isfinite(m[:, 5]) | np.isfinite(m[:, 6])) & d.azero_gspphot.notna().values & d.mh_gspphot.notna().values
def fam(d): return F.family(d, Z, d.A.values, d.sA.values, d.plx.values, d.M1.values)
def K(d): m, e = F.clean(d); r = Z.res(m, d.plx.values, d)[:, 2]; r = r[np.isfinite(r)]; r = np.clip(r, np.median(r) - .3, np.median(r) + .3); return r.mean(), r.std() / len(r)**.5
def fake(h, dark, lo=.3, hi=.6):
    """quiet stars like the hosts h, with the pull of a dark companion of the same mass, or with a white dwarf and the added light of a red dwarf"""
    X = lambda d: np.c_[(d.phot_bp_mean_mag - d.phot_rp_mean_mag) / .05, (d.phot_g_mean_mag + 5 * np.log10(d.plx) - 10) / .3, np.log(d.plx) / .3]; t = q.iloc[NearestNeighbors(n_neighbors=1).fit(X(q)).kneighbors(X(h))[1].ravel()].reset_index(drop=True); mg = lambda t: (t.phot_g_mean_mag + 5 * np.log10(t.plx) - 10 - .83 * t.azero_gspphot.clip(0)).values; M1 = F.mlr.mass(mg(t))
    if dark: t["M1"] = M1; t["A"] = F.Apull(M1, h.m2.values, 0.) * (1 + .04 * g.standard_normal(len(t)))
    else: r = np.minimum(g.uniform(lo, hi, len(t)), .9 * M1); w = np.clip(g.normal(.62, .06, len(t)), .5, 1.1); l = 10**(-.4 * (F.absmag(r)[:, 0] - mg(t))); t["A"] = F.Apull(M1, r + w, l) * (1 + .04 * g.standard_normal(len(t))); t = F.add_light(t, r, t.plx.values); t["M1"] = F.mlr.mass(mg(t))
    t["sA"] = .04 * t.A; return t
def line(nm, x, T, n=300): f, b, p = F.share(T, n=n); lo, hi = np.percentile(b[:, 0], [2.5, 97.5]); print("   %s %-46s %4d stars, extra Ks light %+.3f +- %.3f, dark %.2f (%.2f to %.2f)" % (sys.argv[1], nm, len(x), *K(x), f[0], lo, hi), flush=True); return p
q = q[usable(q)].reset_index(drop=True); d = d[usable(d)].reset_index(drop=True); h = pd.concat([d[d.m2 >= .9]] * 3, ignore_index=True)
if "shares" not in sys.argv:
    a, b = fake(h, True), fake(h, False); Ta, Tb = fam(a), fam(b); line("check: quiet stars, dark companion", a, Ta); line("check: white dwarf + red dwarf of 0.3 to 0.6", b, Tb); k = len(h) // 2; line("check: half and half", pd.concat([a[:k], b[k:]]), np.r_[Ta[:k], Tb[k:]]); c = fake(h, False, .12, .3); line("check: white dwarf + red dwarf of 0.12 to 0.3", c, fam(c))
d["p"] = np.nan
for lo, hi in ((.55, .7), (.7, .8), (.8, .9), (.9, 1.), (1., 1.1), (1.1, 1.2), (1.2, 1.4), (1.4, 2.5), (1.2, 2.5)):
    k = d.m2.between(lo, hi).values; p = line("published, %.2f to %.2f Msun" % (lo, hi), d[k], fam(d[k])); d.loc[k, "p"] = p if (lo, hi) != (1.2, 2.5) else d.p[k]
d[["source_id", "p"]].to_csv(H + "p_%s.csv" % sys.argv[1], index=False)
