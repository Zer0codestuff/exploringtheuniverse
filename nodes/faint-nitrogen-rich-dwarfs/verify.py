#!/usr/bin/env python3
"""Checks every headline number of this node from public data (about 15 minutes, 5 GB of download, 4 GB of memory). Options: --quick (8 candidates, one sky patch), --figure (redraws figure1.png).
1 sample: 6 of 48 sky patches are selected again in the Gaia archive.  2 spectra: the row groups that hold the candidates are read from the Gaia bulk files; luminosity offset, CN strength and
gravity are measured again for the candidates and for all sample stars in the same row groups.  3 light in the infrared from 2MASS.  4 counts, classes and limits.  5 what the gravity can say (Gaia, LAMOST from VizieR, GitHub).  6 metal content.
Not repeated: the training of the 40 patterns and of the regression, and the reduction of all other spectra (1.8 TB); their results are in lib/model.npz and stars.parquet."""
import os, sys, io, time, numpy as np, pandas as pd, requests
from scipy.stats import chi2
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib")
import spec, remote as RR
QUICK = "--quick" in sys.argv; RAW = H + "/raw/"; os.makedirs(RAW, exist_ok=True); BAD = []
M = np.load(H + "/lib/model.npz"); S = pd.read_parquet(H + "/stars.parquet"); C = pd.read_csv(H + "/candidates.csv")
def check(name, ok, txt=""): print(("ok    " if ok else "FAIL  ") + name, txt, flush=True); BAD.append(name) if not ok else None
def cached(name, f):
    p = RAW + name + ".parquet"
    if not os.path.exists(p): f().to_parquet(p)
    return pd.read_parquet(p)

# ---------------------------------------------------------------- Gaia archive
COL = """g.source_id,g.ra,g.dec,g.pmra,g.pmdec,g.parallax,g.parallax_error,g.phot_g_mean_mag,g.bp_rp,g.rvs_spec_sig_to_noise as sn,g.rv_renormalised_gof as rvgof,g.rv_nb_transits as nrv,
a.mh_gspspec_calib as mh,a.alphafe_gspspec_calib as alphafe,(g.phot_bp_mean_flux+g.phot_rp_mean_flux)/g.phot_g_mean_flux as fx from gaiadr4.gaia_source g join gaiadr4.ap_rvs a on a.source_id=g.source_id"""
CUT = """g.parallax>2 and g.parallax>25*g.parallax_error and g.bp_rp between 0.85 and 1.9 and g.rvs_spec_sig_to_noise>20 and g.ruwe<1.25 and g.ipd_frac_multi_peak<=2
and a.logg_gspspec>3.3 and a.teff_gspspec between 3700 and 6300 and a.mh_gspspec_calib between -0.6 and 0.6 and a.alphafe_gspspec_calib is not null
and g.phot_g_mean_mag+5*log10(g.parallax/100)>4 and 2.17*g.parallax_error/g.parallax<0.075"""
def tap(q):
    B = "https://gea.esac.esa.int/tap-server/tap/async"
    for k in range(6):
        try:
            u = requests.post(B, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", MAXREC="3000000", QUERY=q), timeout=120, allow_redirects=False).headers["location"]
            t0 = time.time()                                                                      # a job stuck in the queue is started again
            while (ph := requests.get(u + "/phase", timeout=60).text) not in ("COMPLETED", "ERROR", "ABORTED") and time.time() - t0 < 300 * (k + 1): time.sleep(4)
            if ph == "COMPLETED": return pd.read_csv(io.StringIO(requests.get(u + "/results/result", timeout=600).text))
        except (requests.RequestException, KeyError) as e: print("retry", repr(e)[:80])
        time.sleep(20)
    raise SystemExit("Gaia archive not reachable")
def prep(d):
    d = d.copy(); d["mg"] = d.phot_g_mean_mag + 5 * np.log10(d.parallax / 100); d["dfx"] = d.fx - np.polyval(M["dfx"], d.bp_rp - 1.2); return d[d.dfx.abs() < .02].reset_index(drop=True)
print("1. Sample")
patch = [3] if QUICK else [3, 11, 14, 19, 24, 30]; seen = []
for k in patch:
    lo = k << 57; d = prep(cached(f"patch{k}", lambda: tap(f"select {COL} where {CUT} and g.source_id between {lo} and {lo + (1 << 57) - 1}")))
    mine = S[(S.source_id >= lo) & (S.source_id < lo + (1 << 57))]; inn = mine.source_id.isin(d.source_id).mean(); seen.append((len(mine), len(d)))
    check(f"patch {k}", inn > .995, f"{len(mine)} stars searched, {len(d)} fulfil the cuts in the archive, {100*inn:.1f}% of ours among them")
C0 = prep(cached("cand", lambda: tap(f"select {COL} where g.source_id in ({','.join(map(str, C.source_id))})")))
check("all candidates fulfil the cuts", len(C0) == len(C))

# ---------------------------------------------------------------- spectra
print("2. Spectra")
def reduce(key, size, rg, only=None):
    f, p = RR.footer(RR.CDN + key, size); cols = ["source_id", "flux", "flux_error", "index", "combined_ccd_in_index", "combined_ccds"]
    for a, b in RR.spans(p.metadata, cols, [rg]): f.add(a, RR.rng(RR.CDN + key, a, b))
    T = p.read_row_group(rg, columns=cols); f.seg = []; n = spec.nccd(T); fl = spec._dense(T["flux"], np.float32); e = spec._dense(T["flux_error"], np.float32); i = T["source_id"].to_numpy(); nc = T["combined_ccds"].to_numpy()
    k = np.isin(i, S.source_id.values if only is None else only); r = spec.residual(fl[k], e[k], n[k], nc[k], M["Q"]); d = pd.DataFrame(np.asarray(r[4], np.float16), columns=[f"c{q}" for q in range(52)]); d.insert(0, "source_id", i[k]); d["snm"] = r[5]; return d
c = C.head(8) if QUICK else C; out = []
for (key, size, rg), g in c.groupby(["key", "size", "rg"]):
    out.append(cached(f"spec_{os.path.basename(key)[:-8]}_{rg}", lambda: reduce(key, size, rg)))
Z = pd.concat(out).drop_duplicates("source_id"); print(len(Z), "sample stars in", len(out), "row groups")
ids = Z.source_id.values; par = pd.concat([cached(f"par{k}_{len(ids)}", lambda: tap(f"select {COL} where g.source_id in ({','.join(map(str, ids[k:k+4000]))})")) for k in range(0, len(ids), 4000)])
Z = Z.merge(prep(par), on="source_id").merge(S[["source_id", "rs", "dg", "r0"]], on="source_id", suffixes=("", "_ship")); Y = Z[[f"c{q}" for q in range(52)]].values.astype(float)
Z["rs_new"] = Z.mg - spec.design(Y, Z.bp_rp.values, M["m"], M["s"]) @ M["w"]
A = Y - spec.P(Z.bp_rp, Z.mh, Z.alphafe) @ M["cnref"]; Z["cnz"] = (A @ M["cnv"] - M["cnmd"]) / M["cnS"][np.digitize(Z.snm, M["cned"])]
b = np.digitize(Z.snm, M["gsn"]) - 1; B = Y - spec.P(Z.bp_rp, Z.mh, Z.alphafe) @ M["gref"]; Z["dg_new"] = np.einsum("ij,ij->i", M["gP"][b, 0], B - M["gmu"][b])
d = (Z.rs_new - Z.rs).abs(); check("luminosity offsets repeat", d.quantile(.99) < .02, f"99% of {len(Z)} stars within {d.quantile(.99):.4f} mag")
q = c.merge(Z[["source_id", "rs_new", "cnz", "dg_new"]], on="source_id", suffixes=("", "_new")); check("candidates repeat", len(q) == len(c) and (q.rs_new > .395).all(), f"{(q.rs_new > .4).sum()} of {len(c)} above 0.40 mag")
check("CN strength repeats", (q.cnz_new - q.cnz).abs().median() < .3, f"median difference {(q.cnz_new - q.cnz).abs().median():.3f} sigma")

# ---------------------------------------------------------------- infrared
print("3. 2MASS")
def irsa(d):
    dt = 1999.5 - 2017.5; de = d.dec + d.pmdec * dt / 3.6e6; ra = d.ra + d.pmra * dt / 3.6e6 / np.cos(np.radians(d.dec))
    tb = "|sid                 |ra          |dec         |\n|char                |double      |double      |\n" + "".join(f" {s:<20d} {r:12.7f} {e:12.7f} \n" for s, r, e in zip(d.source_id, ra, de))
    a = requests.post("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query", data=dict(spatial="Upload", uradius="2.5", uradunits="arcsec", catalog="fp_psc", outfmt="1", selcols="j_m,h_m,k_m"), files=dict(filename=("t.tbl", tb)), timeout=600).text
    L = [l for l in a.splitlines() if not l.startswith("\\")]; h = [x.strip() for x in L[0].strip("|").split("|")]; pos = [i for i, x in enumerate(L[0]) if x == "|"]
    t = pd.DataFrame([[l[p:r].strip() for p, r in zip(pos[:-1], pos[1:])] for l in L if not l.startswith("|") and l.strip()], columns=h); o = pd.DataFrame({"source_id": t["sid_01" if "sid_01" in t else "sid"].astype(np.int64), "sep": t.dist_x.astype(float)})
    for x in ("j_m", "h_m", "k_m"): o[x] = pd.to_numeric(t[x], errors="coerce")
    return o.sort_values("sep").drop_duplicates("source_id")
u = pd.concat([Z[(Z.rs.abs() < .12) & ~Z.source_id.isin(C.source_id)].drop(columns=["rs"]).sample(min(1500, int((Z.rs.abs() < .12).sum()) - 5), random_state=1), prep(C0)]); u = u.merge(cached(f"tm{len(u)}", lambda: irsa(u)), on="source_id").merge(S[["source_id", "rs"]], on="source_id", how="left"); cand = u.source_id.isin(C.source_id).values
F = lambda d: np.c_[np.ones(len(d)), d.bp_rp - 1.2, (d.bp_rp - 1.2) ** 2, (d.bp_rp - 1.2) ** 3, d.mh, d.mh ** 2, d.mh * (d.bp_rp - 1.2)]; ir = []
for x in ("j_m", "h_m", "k_m"):
    y = (u[x] + 5 * np.log10(u.parallax / 100)).values - np.where(cand, 0, u.rs); k = np.isfinite(y) & ~cand
    for _ in range(5): a = np.linalg.lstsq(F(u)[k], y[k], rcond=None)[0]; r = y - F(u) @ a; s = 1.48 * np.nanmedian(abs(r[k])); k = np.isfinite(y) & ~cand & (abs(r) < 3.5 * s)
    ir.append(r[cand])
w = pd.DataFrame(dict(source_id=u.source_id[cand], ir=np.mean(ir, 0))).merge(C, on="source_id"); w["old"] = w[["dJ", "dH", "dK"]].mean(axis=1); gn = (w.rs - w.ir).abs() < .25; go = (w.rs - w.old).abs() < .25
check("equal deficit in J, H, Ks", (gn == go).mean() > .9, f"{gn.sum()} of {len(w)} candidates are equally faint in the infrared (listed: {go.sum()})")

# ---------------------------------------------------------------- counts, limits
print("4. Counts and limits"); C["ir"] = C[["dJ", "dH", "dK"]].mean(axis=1); cl = np.full(len(C), "unexplained", object); cl[(C.cnpct > .997) | (C.anom > .997)] = "odd chemistry"; cl[C.cnpct > .997] = "nitrogen-rich (CN)"; cl[(C.rs - C.ir).abs() >= .25] = "not grey"
check("classes follow from the listed values", (cl == C.cls).all(), str(pd.Series(cl).value_counts().to_dict())); print("stars searched", len(S), " above 0.40 mag:", (S.rs > .4).sum(), " above 1 mag:", (S.rs > 1).sum(), " held-out half:", ((S.rs > .4) & (S.half == 1)).sum())
g0 = pd.concat([pd.read_parquet(RAW + f"patch{k}.parquet") for k in patch]); g0 = prep(g0).drop(columns=["sn"]).merge(S[["source_id", "rs", "sn"]], on="source_id"); scale = len(S) / len(g0); L = pd.read_csv(H + "/limits.csv"); worst = 0
print("  covered share, stars in which it would show (all stars, and scaled from the sky patches), left over, 95% limit")
for x in L.itertuples():
    f = x.f; m = -2.5 * np.log10(1 - f); G = g0.phot_g_mean_mag; sn = np.where(G + m < 13.8, g0.sn * 10 ** (-.2 * m), g0.sn * 10 ** (-.4 * m)); e = g0.parallax_error * np.where(G + m < 13, 1., 10 ** (.2 * (G + m - np.maximum(G, 13))))
    n = ((sn > 20) & (2.17 * e / g0.parallax < .075) & (g0.rs + m > .4)).sum() * scale; k = int(((C.rs > max(.4, m - .15)) & (cl == "unexplained")).sum()); up = chi2.ppf(.95, 2 * k + 2) / 2; worst = max(worst, abs(np.log(n / x.stars))) if f < .92 else worst
    print(f"  {f:4.2f} {x.stars:9.0f} {n:9.0f} {k:3d}   {up/x.stars:.2e}  = 1 in {x.stars/up:,.0f}"); BAD.append(f"left over {f}") if k != x.unexplained else None
check("numbers of stars agree between patches and full sample", worst < .3, f"within {100*(np.exp(worst)-1):.0f}%")
cn = C[(C.cnz > 4) & (cl != "not grey")]
def visits():
    o = []
    for r in cn.itertuples():
        for x in r.rvfile.split(";"):
            key, size, rg = x.rsplit(":", 2); f, p = RR.footer(RR.CDN + key, int(size)); cols = ["source_id", "radial_velocity", "radial_velocity_error", "obs_time_rv"]
            for a, b in RR.spans(p.metadata, cols, [int(rg)]): f.add(a, RR.rng(RR.CDN + key, a, b))
            t = p.read_row_group(int(rg), columns=cols).to_pandas(); o.append(t[(t.source_id == r.source_id) & np.isfinite(t.radial_velocity)])
    return pd.concat(o)
V = cached("visits", visits); X = []
for i, g in V.groupby("source_id"):
    r = g.radial_velocity - g.radial_velocity.median(); k = r.abs() < 5 * np.hypot(1.48 * r.abs().median(), g.radial_velocity_error); h = g[k]; w = 1 / h.radial_velocity_error ** 2; mu = (h.radial_velocity * w).sum() / w.sum(); X.append((i, len(g), int((~k).sum()), h.radial_velocity.std(), h.radial_velocity_error.median(), (((h.radial_velocity - mu) / h.radial_velocity_error) ** 2).sum() / (len(h) - 1)))
X = pd.DataFrame(X, columns=["source_id", "visits", "dropped", "scatter", "error", "chi2"]); print(X.round(2).to_string(index=False)); check("nitrogen-rich stars: constant velocity", len(X) == len(cn) and X.chi2.median() < 1.2 and X.chi2.max() < 2, f"{len(X)} stars, median reduced chi square {X.chi2.median():.2f}, largest {X.chi2.max():.2f}, median scatter {X.scatter.median():.1f} km/s")

# ---------------------------------------------------------------- gravity
print("5. Does the gravity in the spectrum weigh these stars? (it does not)"); T = S[S.dg.notna()]; Od = T[(T.r0.abs() < .12) & (T.rs.abs() < .12)]
for lo, hi in ((-1.6, -1.3), (-1.3, -1.1), (-.05, .05), (.05, .15), (.15, .3)):
    k = T[T.r0.between(lo, hi) & (T.sn > 50) & T.bp_rp.between(.85, 1.15)]; print(f"  Gaia, stars {lo:+.2f} to {hi:+.2f} mag from the main sequence: {len(k):6d}, gravity expected {.4*k.r0.median():+.2f}, found {k.dg.median():+.3f} dex")
def offset(b, mh, sn, dg):
    d = ((Od.bp_rp - b) / .03) ** 2 + ((Od.mh - mh) / .08) ** 2 + (np.log(Od.sn / sn) / .2) ** 2; l, m, h = np.percentile(Od.dg[d.nsmallest(300).index], [16, 50, 84]); return dg - m, (h - l) / 2
def weigh(k): wt = 1 / (k.e ** 2 + .05 ** 2); m = (k.dlogg * wt).sum() / wt.sum(); eq = (.4 * k.rs * wt).sum() / wt.sum(); return m, wt.sum() ** -.5, eq, 10 ** (m - eq)
o = pd.DataFrame([(r.source_id, r.rs, r.cnz, r.cls, *offset(r.bp_rp, r.mh, r.sn_s, r.dg_new)) for r in q[q.bp_rp <= 1.15].merge(S[["source_id", "sn"]], on="source_id", suffixes=("", "_s")).itertuples()], columns=["source_id", "rs", "cnz", "cls", "dlogg", "e"])
z = Od[Od.sn > 30].sample(3000, random_state=5); z = pd.DataFrame([(0, 0., 0., "ordinary", *offset(r.bp_rp, r.mh, r.sn, r.dg)) for r in z.itertuples()], columns=o.columns); z["rs"] = np.random.default_rng(5).uniform(.4, .9, len(z)); W = {}
for n, k in (("nitrogen-rich", o[(o.cnz > 4) & (o.cls != "not grey")]), ("no clear cause", o[(o.cls == "unexplained") & (o.cnz <= 4)]), ("not faint in the infrared", o[o.cls == "not grey"]), ("ordinary, dimmed on paper", z)):
    if len(k) > 1: W[n] = weigh(k); print(f"  {n:26s} {len(k):4d} stars, gravity {W[n][0]:+.3f} +- {W[n][1]:.3f}, a small star of normal mass {W[n][2]:+.2f}, 'mass ratio' {W[n][3]:.2f}")
if not QUICK: check("the test gives the same 'mass' with and without strong CN, and for ordinary stars dimmed on paper", max(abs(W[n][3] - W["nitrogen-rich"][3]) for n in ("no clear cause", "ordinary, dimmed on paper")) < .06, "so it does not measure mass")
def lamost():
    o = []
    for dec in ("10..11", "20..21", "30..31", "40..41", "5..6"):
        t = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": "V/156/dr7slrs", "-out": "RAJ2000,DEJ2000,Teff,logg,[Fe/H],snrg", "DEJ2000": dec, "Teff": "4300..6300", "logg": ">3.6", "snrg": ">40", "-out.max": "90000"}, timeout=900).text
        L = [l for l in t.splitlines() if l and not l.startswith("#")]; o.append(pd.read_csv(io.StringIO("\n".join([L[0]] + L[3:])), sep="\t"))
    o = pd.concat(o); o.columns = ["ra", "de", "teff", "logg", "feh", "sn"]; return o
R = cached("lamost2", lamost); J = pd.read_csv(H + "/lamost_match.csv.gz").merge(S[["source_id", "rs", "r0"]], on="source_id"); uv = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
from scipy.spatial import cKDTree
de = g0.dec - 4 * g0.pmdec / 3.6e6; ra = g0.ra - 4 * g0.pmra / 3.6e6 / np.cos(np.radians(g0.dec)); h, i = cKDTree(uv(R.ra, R.de)).query(uv(ra, de)); k = np.degrees(h) * 3600 < 2.5
x = g0[k][["source_id"]].reset_index(drop=True).join(R.iloc[i[k]].reset_index(drop=True)[["logg", "teff"]]).merge(J, on="source_id", suffixes=("", "_l")); check("LAMOST values of the matched stars repeat", len(x) > 50 and ((x.logg - x.logg_l).abs() < .15).mean() > .9, f"{len(x)} stars downloaded again, {100*((x.logg - x.logg_l).abs() < .001).mean():.0f}% identical (others: another spectrum of the same star)")
A_ = J[(J.r0.abs() < .1) & (J.rs.abs() < .1)]
def near(t, f, s=0): k = ((A_.teff - t).abs() < 60) & ((A_.feh - f).abs() < .08) & (A_.source_id != s); return (A_.logg[k].median(), A_.MG[k].median()) if k.sum() >= 10 else (np.nan, np.nan)
J[["dl", "dM"]] = [(r.logg - a, r.MG - b) for r in J.itertuples() for a, b in [near(r.teff, r.feh, r.source_id)]]; LB = J.groupby(pd.cut(J.dM, [-1.6, -1, -.6, -.3, -.1, .1, .2, .3, .45, 1.2]), observed=True).agg(n=("dl", "size"), dM=("dM", "median"), dl=("dl", "median"), sd=("dl", "std")); LB["se"] = 1.25 * LB.sd / LB.n ** .5; LB["expected"] = .4 * LB.dM
print("  LAMOST gravity against faintness at equal temperature and metal content"); print(LB.round(3).to_string()); check("the LAMOST gravity does not follow the size of small stars", LB.dl.iloc[-1] < .05 and LB.expected.iloc[-1] > .2, f"{LB.n.iloc[-1]} stars {LB.dM.iloc[-1]:.2f} mag too faint: {LB.dl.iloc[-1]:+.3f} +- {LB.se.iloc[-1]:.3f}, expected {LB.expected.iloc[-1]:+.2f}")
m = cached("members", lambda: pd.read_csv("https://raw.githubusercontent.com/DreamScale123/tyc-1463-557-1/HEAD/cn_census/members.csv")[["gaia_dr3", "kind", "D_star", "teff", "feh", "logg"]]); m = m[m.kind == "member"].copy(); m["dl"] = [r.logg - near(r.teff, r.feh)[0] for r in m.itertuples()]; m = m[m.dl.notna()]; mm, me = m.dl.mean(), m.dl.std() / len(m) ** .5
check("nitrogen-rich stars of the earlier list: LAMOST gravity like ordinary dwarfs", len(m) >= 8 and abs(mm) < 3 * me, f"{len(m)} stars with enough comparison stars, {mm:+.3f} +- {me:.3f} dex above ordinary dwarfs; a small star of normal mass {.4*m.D_star.mean():+.2f}")
print("6. How poor in metals would the nitrogen-rich stars have to be?"); g0["MG"] = g0.phot_g_mean_mag + 5 * np.log10(g0.parallax / 100); n = Z.merge(C[(C.cnz > 4) & (cl != "not grey")][["source_id"]], on="source_id"); n["MG"] = n.phot_g_mean_mag + 5 * np.log10(n.parallax / 100); P_ = g0[g0.r0.abs() < .35] if "r0" in g0 else g0.merge(S[["source_id", "r0"]], on="source_id").query("abs(r0) < .35")
D = np.array([r.MG - P_.MG[((P_.bp_rp - r.bp_rp).abs() < .03) & P_.mh.between(-.6, -.45)].median() for r in n.itertuples()]); check("metal content alone", (D > .1).mean() > .6, f"{(D > .1).sum()} of {len(D)} are more than 0.1 mag fainter than ordinary dwarfs of the same colour with [M/H] -0.6 to -0.45; listed metal content of the {len(D)}: {n.mh.min():+.2f} to {n.mh.max():+.2f}")

if "--figure" in sys.argv:
    import figure; figure.draw(S, C, cl, o, z, LB, m, H + "/figure1.png")
print("ALL CHECKS PASSED" if not BAD else "FAILED: " + ", ".join(BAD)); sys.exit(bool(BAD))
