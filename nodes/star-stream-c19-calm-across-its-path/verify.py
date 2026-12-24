"""Re-derive the numbers of this node from public data: C-19 members (Zenodo 20274724 and 15240247), S5 DR1 (Zenodo 4695135), Gaia DR4 (bulk files, byte ranges), single exposures of DESI DR1 (8.5 GB, streamed, few rows kept). About 15 to 25 minutes, 2 GB of memory.
Needs numpy, pandas, scipy, scikit-learn, astropy, requests, pyarrow (matplotlib for --figure). The model streams are not simulated again: model_streams.csv is counted, and the stars in model_stars.parquet are measured like C-19."""
import os, sys, io, re, time, zipfile, numpy as np, pandas as pd, requests, urllib.request; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import c19 as T, bulk as B; from concurrent.futures import ThreadPoolExecutor; from astropy.io import fits
C = os.path.join(H, "cache"); os.makedirs(C, exist_ok=True); FAIL = []; K = T.K
def check(name, got, lo, hi): ok = lo <= got <= hi; FAIL.extend([] if ok else [name]); print("  %-92s %8.3f  [%g, %g] %s" % (name, got, lo, hi, "ok" if ok else "FAILED"), flush=True)
def get(u):
    for i in range(7):
        try:
            r = requests.get(u, timeout=300)
            if r.status_code == 200: return r.content
        except requests.RequestException: pass
        time.sleep(2 ** i)
    raise IOError(u)
def cached(name, fn):
    p = os.path.join(C, name + ".parquet")
    if not os.path.exists(p): fn().to_parquet(p)
    return pd.read_parquet(p)
COL = "source_id ra dec pmra pmdec pmra_error pmdec_error pmra_pmdec_corr parallax parallax_error phot_g_mean_mag ruwe ipd_frac_multi_peak astrometric_excess_noise".split(); ZEN = "https://zenodo.org/api/records/%s/files/%s/content"
def tab(b): a = fits.open(io.BytesIO(b))[1].data; return pd.DataFrame({c: (np.char.strip(np.asarray(a[c]).astype(str)) if a[c].dtype.kind in "SU" else np.asarray(a[c]).astype(np.asarray(a[c]).dtype.newbyteorder("="))) for c in a.names if a[c].ndim == 1})
def load_desi(): z = zipfile.ZipFile(io.BytesIO(get(ZEN % ("20274724", "figure_data_final.zip")))); return tab(z.read([n for n in z.namelist() if n.endswith("/msrgb_members_allcols.fits") and "MACOSX" not in n][0]))[["TARGET_RA", "TARGET_DEC", "TARGETID", "GAIA_SOURCE_ID", "VRAD", "VRAD_ERR", "FEH", "FEH_ERR", "stream_prob", "phi1", "phi2", "PMRA_ERROR", "PMDEC_ERROR"]]
def load_yuan(): return pd.read_csv(io.BytesIO(get(ZEN % ("15240247", "C-19_memberlist_2025.csv"))), dtype={"source_id": "int64"})
def load_s5(): s = tab(get(ZEN % ("4695135", "s5_pdr1_light.fits"))); s["stream"] = s.field.str.replace(r"[-_].*", "", regex=True); return s[(s.good_star_pb > .5) & (s.primary == 1) & (s.feh50 < -1) & (s.vel_calib_std < 5) & (s.gaia_source_id > 0) & s.stream.str.lower().isin(["jhelum", "atlas", "aliqa", "sgr"])][["gaia_source_id", "stream", "vel_calib", "vel_calib_std", "feh50", "feh_calib_std"]]
print("1. Stars"); desi, yuan, s5 = cached("desi", load_desi), cached("yuan", load_yuan), cached("s5", load_s5); dr4 = cached("dr4", lambda: B.rows("GaiaSource/", np.unique(np.r_[desi.GAIA_SOURCE_ID.astype("int64"), yuan.source_id[yuan.rv.notna()], s5.gaia_source_id.astype("int64")]), COL)); R = T.rot_fit(desi.TARGET_RA.values, desi.TARGET_DEC.values, desi.phi1.values, desi.phi2.values)
a = pd.DataFrame(dict(id=desi.GAIA_SOURCE_ID.astype("int64"), V=desi.VRAD, eV=desi.VRAD_ERR, feh=desi.FEH, efeh=desi.FEH_ERR, prob=desi.stream_prob, src=0)).sort_values("eV").drop_duplicates("id"); a["eV"] = np.hypot(a.eV, .92); a = a.merge(dr4, left_on="id", right_on="source_id"); al = a; a = a[a.prob > .5]
y = yuan[yuan.rv.notna() & (yuan.rv_err < 3)]; b = pd.DataFrame(dict(id=y.source_id, V=y.rv, eV=np.hypot(y.rv_err, .5), feh=y.feh, efeh=y.feh_err.fillna(.2), prob=1., src=1, e3=np.sqrt(y.pmra_error * y.pmdec_error), finder=y.label == "old")).drop_duplicates("id").merge(dr4, left_on="id", right_on="source_id")
for k in ("pmra_error", "pmdec_error"): b[k] = np.hypot(b[k], .010 / 1.07)                                        # common error of neighbours, for these bright stars
f1, f2 = T.frame(b.ra, b.dec, R); b = b[(f1 > -10) & (f1 < 40)]; new = b[~b.id.isin(al.id)]; both = pd.concat([al[(al.prob > .5) & ~al.id.isin(b.id)], b])
D1, D2, D3 = (T.data(t, "C-19", R) for t in (a, new, both)); check("DESI members used", len(D1["x"]), 32, 32); check("new stars used (Yuan et al., not in the DESI table)", len(D2["x"]), 15, 15); check("both", len(D3["x"]), 47, 47)
print("2. Error scale from quasars in the field of C-19")
def quasars():
    h = np.unique(al.source_id.values.astype("int64") >> 49); L = [(f, n) for f, n in B.files("Extra-galactic/QsoCandidates/") if ((h << 49 <= B.region(f)[1]) & (((h + 1) << 49) > B.region(f)[0])).any()]
    def one(z): d = B.table(*z, ["source_id", "classprob_dsc_combmod_quasar"]); return d.source_id.values[(d.classprob_dsc_combmod_quasar > .99).values & np.isin(d.source_id.values >> 49, h)]
    with ThreadPoolExecutor(8) as ex: i = np.concatenate(list(ex.map(one, L)))
    return B.rows("GaiaSource/", i, COL)
q = cached("quasars", quasars); q = q[q.pmra.notna() & (q.ruwe.fillna(9) < 1.4) & ((q.parallax / q.parallax_error).abs() < 5) & (q.astrometric_excess_noise < 5) & q.phot_g_mean_mag.between(16.5, 20)]; _, _, m1, m2, e1, e2, _ = T.motion(q, R); mad = lambda z: 1.4826 * np.median(np.abs(z - np.median(z))); check("quasars", len(q), 500, 5000); check("listed errors must be multiplied by, along", mad(m1 / e1), 1.0, 1.15); check("the same across (used: 1.06)", mad(m2 / e2), 1.0, 1.15)
print("3. Spreads in three directions, km/s (2.5 and 97.5 percent)"); S = {}
def show(l, D, n="C-19", N=24000, seed=3, fb=0.): X, p = T.fit(D, n, N, seed, fb); r = T.result(X, D, p); S[l] = r; print("   %-38s" % l, "stars %.0f" % r["n"], " ".join("%s %.1f (%.1f to %.1f)" % (k, *r[k]) for k in ("sight", "along", "across", "free")), flush=True); return r
r = show("C-19, all 47", D3); check("across", r["across"][0], 1.2, 2.0); check("   lower limit", r["across"][1], .05, 1.0); check("   upper limit", r["across"][2], 2.7, 3.5); check("line of sight", r["sight"][0], 7.1, 8.3); check("   lower limit", r["sight"][1], 5.2, 6.3); check("along (depth included)", r["along"][0], 6.7, 7.9); check("without any effect of distance", r["free"][0], 2.9, 3.7); check("   lower limit", r["free"][1], 1.6, 2.5); check("   upper limit (calm needed < 3.9: undecided)", r["free"][2], 4.3, 5.4)
r = show("C-19, DESI stars", D1); check("across, DESI stars, upper limit", r["across"][2], 2.3, 3.6); check("free, DESI stars, upper limit", r["free"][2], 4.5, 6.2); r = show("C-19, new stars", D2); check("across, new stars", r["across"][0], .8, 1.8); check("   upper limit", r["across"][2], 2.8, 4.2)
print("4. Double stars"); ids = set(desi.TARGETID)
def exposures(s):
    """stream one single exposure file of DESI DR1; keep the members and very metal-poor stars"""
    TY = {"L": "?", "X": "u1", "B": "u1", "I": ">i2", "J": ">i4", "K": ">i8", "E": ">f4", "D": ">f8"}; f = urllib.request.urlopen("https://data.desi.lbl.gov/public/dr1/vac/dr1/mws/iron/v1.0/rv_output/240521/rvpix_exp-%s.fits" % s, timeout=180)
    def exact(n):
        v = bytearray()
        while len(v) < n:
            c = f.read(n - len(v))
            if not c: raise EOFError
            v += c
        return bytes(v)
    def header():
        h = {}
        while True:
            t = exact(2880).decode("latin1")
            for i in range(0, 2880, 80):
                c = t[i:i + 80]
                if c[:8].strip() == "END": return h
                if c[8] == "=": v = c[10:]; h[c[:8].strip()] = v.split("'")[1].strip() if v.strip().startswith("'") else v.split("/")[0].strip()
    header(); h = header(); d = []
    for i in range(1, int(h["TFIELDS"]) + 1): m = re.match(r"(\d*)([A-Z])", h["TFORM%d" % i]); k = int(m[1] or 1); d.append((h["TTYPE%d" % i], "S%d" % k if m[2] == "A" else TY[m[2]], () if k == 1 or m[2] == "A" else (k,)))
    d = np.dtype(d); n = int(h["NAXIS2"]); O = []; i = 0; assert d.itemsize == int(h["NAXIS1"])
    while i < n:
        k = min(100000, n - i); v = np.frombuffer(exact(k * d.itemsize), d); i += k; v = v[((v["FEH"] < -2.7) & (v["VRAD_ERR"] < 4) & (v["LOGG"] < 3.5) & (v["REF_ID"] > 0)) | np.isin(v["TARGETID"], list(ids))]; O.append(pd.DataFrame({c: v[c].astype(v[c].dtype.newbyteorder("=")) if v[c].dtype.kind != "S" else np.char.strip(v[c].astype(str)) for c in ("VRAD", "VRAD_ERR", "LOGG", "FEH", "RVS_WARN", "REF_ID", "TARGETID", "EXPID", "RR_SPECTYPE")}))
    return pd.concat(O).assign(file=s)
e = pd.concat([cached("exp-" + s, lambda: exposures(s)) for s in ("main-bright", "main-dark")]); e = e[(e.RVS_WARN == 0) & (e.RR_SPECTYPE == "STAR")]; i = desi[desi.GAIA_SOURCE_ID.astype("int64") == 2760807387346283648].TARGETID.iloc[0]; v = e[e.TARGETID == i].sort_values("EXPID"); check("Gaia DR4 2760807387346283648: change between two exposures, km/s", v.VRAD.iloc[-1] - v.VRAD.iloc[0], 11.5, 13.); check("   its error", np.hypot(v.VRAD_ERR.iloc[-1], v.VRAD_ERR.iloc[0]), 1., 1.4)
m = b.merge(al, on="id", suffixes=("", "_d")); z = (m.V_d - m.V) / np.hypot(m.eV, m.eV_d); print("   stars with a speed in both lists: difference (km/s), in errors:", [(round(p, 1), round(s, 1)) for p, s in zip(m.V_d - m.V, z)]); check("stars that differ by more than 2.5 errors, of 6", (z.abs() > 2.5).sum(), 2, 2)
s = e[(e.FEH < -2.7) & (e.LOGG < 3.5) & (e.VRAD_ERR < 4) & (e.REF_ID > 0)].sort_values(["TARGETID", "EXPID"]); f, l = s.groupby("TARGETID").first(), s.groupby("TARGETID").last(); w = (l.EXPID - f.EXPID) > 2000; z = (l.VRAD - f.VRAD)[w].values; e2 = (l.VRAD_ERR**2 + f.VRAD_ERR**2)[w].values; from scipy.optimize import minimize; gs = lambda z, s: np.exp(-.5 * (z / s)**2) / s / 2.5066
def pairs(z, e2):
    def nl(p): h = 1 / (1 + np.exp(-p[1])); c = np.sqrt(e2 * np.exp(2 * p[3]) + 2 * np.exp(2 * p[0])); return -np.log(.995 * ((1 - h) * gs(z, c) + h * gs(z, np.hypot(c, 1.4142 * np.exp(p[2])))) + .005 / 400).sum() + .5 * ((p[2] - 2) / .7)**2 + .5 * (p[3] / .3)**2
    p = min((minimize(nl, [l0, -2, 2, 0], method="Nelder-Mead", options=dict(maxiter=5000, maxfev=5000)) for l0 in (-1, .5)), key=lambda r: r.fun).x; return 1 / (1 + np.exp(-p[1])), np.exp(p[2])
p0 = pairs(z, e2); rng = np.random.default_rng(1); eb = np.std([pairs(z[j], e2[j])[0] for j in (rng.integers(0, len(z), len(z)) for _ in range(20))]); print("   similar giants observed again more than 2000 exposures later:", len(z), "| share that varies %.3f +- %.3f, by %.1f km/s" % (p0[0], eb, p0[1])); check("share of similar giants that vary", p0[0], .06, .3)
r = show("C-19, all 47, 20 percent double stars", D3, fb=.2); check("line of sight with 20 percent double stars", r["sight"][0], 6.2, 7.5); check("   lower limit", r["sight"][1], 4.0, 5.6)
b2 = both.copy(); b2["eV"] = np.where(b2.src == 1, np.hypot(b2.eV, 2.), b2.eV); r = show("C-19, all 47, 2 km/s more error (Yuan)", T.data(b2, "C-19", R)); check("line of sight if the errors of Yuan et al. are 2 km/s", r["sight"][0], 6.6, 8.2); check("   lower limit", r["sight"][1], 4.4, 6.2); check("   across, upper limit", r["across"][2], 2.7, 3.6)
print("5. The tie between line of sight and along, and the order across the width"); t3 = T.Tie(D3); t3.sample()
for l, D, lo, hi, q0, q1, l1, h1, p0, p1 in (("DESI stars, where it was found", D1, -.65, -.5, 0, .002, -.46, -.32, .01, .04), ("new stars alone", D2, -.65, -.5, .015, .03, -.38, -.26, .12, .2), ("all 47", D3, -.65, -.55, 0, .0003, -.48, -.38, .001, .004)):
    o, q = T.chance(D, 0); check("weighted correlation, " + l, o, lo, hi); check("   share of shuffled samples as low, track fitted again", q, q0, q1); o, q = T.chance(D, 1); check("   the same with the slope in phi2 taken out", o, l1, h1); check("   share of shuffled samples as low", q, p0, p1)
for l, D, a0, a1, b0, b1, q0, q1 in (("all 47", D3, 3., 4.2, -4.2, -3., 0, .0003), ("DESI stars", D1, 2.4, 3.6, -4.1, -2.9, 0, .003), ("new stars", D2, 4.5, 8.5, -7., -4., .01, .05)):
    o = T.measure(D); _, q = T.slope_chance(D); print("   slopes per degree of phi2, %s: sight %.1f +- %.1f, along %.1f +- %.1f, across %.1f +- %.1f | one bell curve, sight %.1f, without the slope %.1f" % (l, *np.c_[o["b"], o["eb"]].ravel(), o["s0"][0][0], o["s1"][0][0])); check("slope in sight, " + l, o["b"][0], a0, a1); check("slope along, " + l, o["b"][1], b0, b1); check("   share of samples with shuffled phi2 that differ as much", q, q0, q1)
    if l == "all 47": check("   across changes little", abs(o["b"][2]), 0, 1.); dz = (o["b"][0] - o["b"][1]) / np.hypot(*o["eb"][:2]); check("   difference of the two slopes, in errors", dz, 5., 6.5); check("sight, one bell curve", o["s0"][0][0], 7.5, 8.5); check("   without the slope", o["s1"][0][0], 6.2, 7.2)
bg = {l: T.field(D, np.array([T.ME["C-19"]["vg"], 0, 0])) for l, D in (("all", D3), ("DESI", D1))}; pc = lambda z: np.percentile(z, [50, 2.5, 97.5])
for l, D, k, fb, c in (("all", D3, 0, 0., (7.2, 8.4, 5.2, 6.3, 9.5, 11.2)), ("all", D3, 1, 0., (5.2, 6.3, 3.1, 4.3, 7.4, 8.9)), ("all", D3, 1, .2, (4.5, 5.7, 2.5, 3.9, 6.8, 8.4)), ("DESI", D1, 1, .2, (0, 3., 0, .8, 3., 5.6))):
    X = T.Full(D, k, bg[l], fb).sample(80000); Z = np.array([T.cov(x) for x in X]); v0, v1, v2 = pc(np.sqrt(Z[:, 0, 0])); vc = pc(np.sqrt(Z[:, 2, 2])); n = T.normal(R, D); h = pc(np.sqrt(np.einsum("ij,gjk,ik->gi", n, Z, n).mean(1))); w = "full fit, %s stars%s%s" % (l, ", slope taken out" if k else "", ", 20 percent double stars" if fb else ""); print("   %-62s sight %.1f (%.1f to %.1f) | across %.1f (%.1f to %.1f) | along the normal of the orbital plane %.1f (%.1f to %.1f)" % (w, v0, v1, v2, *vc, *h)); check(w + ": sight", v0, c[0], c[1]); check("   lower limit", v1, c[2], c[3]); check("   upper limit", v2, c[4], c[5])
    if (l, k) == ("all", 0): check("   along the normal of the orbital plane", h[0], 3., 3.9); check("      lower limit", h[1], 1.7, 2.6); check("      upper limit", h[2], 4.5, 5.7); check("   angle between across and the normal", np.degrees(np.arccos(np.abs(n[:, 2]))).mean(), 19, 21); check("   line of sight out of the plane", np.degrees(np.arcsin(np.abs(n[:, 0]))).mean(), 18.5, 20.5)
    if (l, k, fb) == ("all", 1, 0.): check("   along the normal, slope taken out", h[0], 1.6, 2.7); check("      upper limit", h[2], 3., 4.2)
i = np.sort(np.argsort(np.hypot(D3["ea"], D3["eb"]))[10:]); o = T.measure({k: v[i] for k, v in D3.items()})["s0"][2]; check("across without the ten sharpest stars", o[0], 2., 2.9); check("   upper limit", o[2], 4., 5.1)
X = t3.X[::8]; A = np.array([T.cov(x) for x in X]); w = np.linalg.eigvalsh(A)**.5; check("spread along the main direction, km/s", np.median(w[:, 2]), 9.5, 11.5); check("spread in the third direction", np.median(w[:, 0]), 1.0, 2.5)
phi = D3["phi1"]; tn, en = T.directions(R); ob = {}; near, far = T.directions(R, .9)[0], T.directions(R, 1.1)[0]
for l, k, lo, hi in (("all", phi > -99, -46, -36), ("phi1 < 14", phi < 14, -38, -26), ("phi1 > 14", phi >= 14, -62, -42)): o = t3.angle(k); ob[l] = o; print("   %-10s direction %.0f (%.0f to %.0f) degrees | orbit turned in its plane %.0f (%.0f at 16.2 kpc, %.0f at 19.8) | energy %.0f" % (l, *o, *(T.mean_angle(z, phi[k]) for z in (tn, near, far, en)))); check("direction of the tie, " + l, o[0], lo, hi)
check("orbit turned in its plane, phi1 < 14", T.mean_angle(tn, phi[phi < 14]), -34, -28); check("orbit turned in its plane, phi1 > 14 (outside the measured range)", T.mean_angle(tn, phi[phi >= 14]), -83, -75); check("energy, phi1 < 14 (wrong sign)", T.mean_angle(en, phi[phi < 14]), 55, 72); check("energy, phi1 > 14 (wrong sign)", T.mean_angle(en, phi[phi >= 14]), 35, 60)
print("6. Would the choice of the stars hide a warm stream?"); k18 = K * 18; e3, e4, old = k18 * new.e3.values, 1.07 * k18 * np.sqrt(new.pmra_error * new.pmdec_error).values, new.finder.values; rng = np.random.default_rng(0); gr = np.linspace(0, 30, 301)
def ml(r, e): v = gr[:, None]**2 + e**2; return gr[np.argmin((r * r / v + np.log(v)).sum(1))]
for sg in (6, 8):
    o = {"cut of 30 km/s": [], "worst case": []}
    for _ in range(300):
        i = np.tile(np.arange(len(new)), 40); t = rng.normal(0, sg, (2, len(i))); y4 = t + rng.normal(size=t.shape) * e4[i]; y3 = y4 + rng.normal(size=t.shape) * np.sqrt(np.maximum(e3[i]**2 - e4[i]**2, 0)); box = (np.abs(y3) < 30).all(0); sf = rng.random(len(i)) < np.exp(-.5 * (y3**2).sum(0) / (9 + e3[i]**2))
        for l, w in (("cut of 30 km/s", box), ("worst case", np.where(old[i], sf, box))): j = np.concatenate([np.where(w & (i == h))[0][:1] for h in range(len(new))]); o[l].append(ml(y4[1, j], e4[i[j]]))
    for l in o: check("true %d km/s across, new stars, %s: found" % (sg, l), np.median(o[l]), .7 * sg, 1.05 * sg)
print("7. Other streams, same method")
def s5t(n): c = s5[s5.stream.str.lower() == n.lower()]; return pd.DataFrame(dict(id=c.gaia_source_id.astype("int64"), V=c.vel_calib, eV=c.vel_calib_std, feh=c.feh50, efeh=c.feh_calib_std)).sort_values("eV").drop_duplicates("id").merge(dr4, left_on="id", right_on="source_id")
def sgr():
    t = s5t("Sgr"); Q = T.rot_ends("Sgr"); f1, f2, m1, m2, *_ = T.motion(t, Q); sx = T.sun(f1, f2, Q); k = np.abs(t.V.values - 140) < 25; X = np.c_[m1[k], m2[k]]; m = np.median(X[np.hypot(*(X - X[np.argmax(np.exp(-.5 * ((X[:, None] - X[None])**2).sum(2) / .25**2).sum(1))]).T) < .5], 0); T.ME["Sgr"] = dict(phi1=0., al=K * 26.5 * m[0] + sx[0].mean(), ac=K * 26.5 * m[1] + sx[1].mean(), vg=np.median((t.V.values + sx[2])[k])); return t
for n, lo, hi, u0 in (("Jhelum", 7.5, 12, 6.), ("Sgr", 17, 20, 15.), ("ATLAS", 3., 4.2, 2.), ("Aliqa", 4.2, 7.2, 3.)): t = sgr() if n == "Sgr" else s5t(n); r = show(n, T.data(t, n, T.rot_ends(n)), n, seed=0); check(n + ": without any effect of distance", r["free"][0], lo, hi); check("   lower limit", r["free"][1], u0, hi)
print("8. Model streams (table)"); M = pd.read_csv(os.path.join(H, "model_streams.csv")); warm, calm, tied = M.sight >= 5.7, M.across <= 3.1, M.tie <= -.5; c1, c0, dw, ha = (M.kind == "cluster") & (M.clump_percent > 0), (M.kind == "cluster") & (M.clump_percent == 0), M.kind == "dwarf", M.kind == "halo"; ex = M.kind == "expanded"
for l, k, n, x, w in (("clusters with dark clumps", c1, 54, 7, 17), ("clusters without clumps", c0, 36, 0, 2), ("dwarf galaxies of 1e6 to 3e7 Msun", dw, 55, 0, 41), ("stars in a dark halo, after Errani et al.", ha, 12, 0, 1), ("clusters flown apart at birth", ex, 52, 0, 42)): check(l + ": streams", k.sum(), n, n); check("   as warm in sight as C-19 (true spreads)", (k & warm).sum(), w, w); check("   also calm across and tied (limits of C-19)", (k & warm & calm & tied).sum(), x, x)
print("9. Model streams measured like the data: 40 samples of 47 stars from each"); MS = pd.read_parquet(os.path.join(H, "model_stars.parquet")); O = []
for i, d in MS.groupby("stream"):
    for z in T.mocks(d, D3, 40, i): O.append((i, z["s0"][0][0], z["s0"][2][0], z["tie0"], z["b"][0], z["b"][1], (z["b"][0] - z["b"][1]) / np.hypot(*z["eb"][:2])))
O = pd.DataFrame(O, columns="stream sight across tie bs ba dz".split()); kd = np.where(c1, "clumps", np.where(M.kind == "cluster", "cluster", M.kind)); O["kind"] = kd[O.stream]; O["hot"] = O.sight >= 6.4; O["like"] = O.hot & (O.across <= 1.8) & (O.tie <= -.5); O["order"] = O.hot & (O.dz >= 4.5) & (O.bs > 0) & (O.ba < 0)
for k, h0, h1, l0, l1, o0, o1 in (("cluster", 6, 13, 0, .2, 0, 5), ("clumps", 26, 36, .5, 2.2, 45, 60), ("expanded", 68, 79, 0, .4, 0, 5), ("dwarf", 65, 75, 0, .1, 2, 8), ("halo", 4, 13, 0, .3, 0, 5)):
    u = O[O.kind == k]; v = u[u.hot].groupby("stream").order.agg(["size", "mean"]); v = v[v["size"] >= 8]; print("   %-9s samples %d, warm %.1f percent, warm + calm across + tied %d, streams that are warm in 8 or more samples: %d, of these with the ordered slope in half of them: %d" % (k, len(u), 100 * u.hot.mean(), u.like.sum(), len(v), (v["mean"] >= .5).sum())); check(k + ": samples with sight >= 6.4, percent", 100 * u.hot.mean(), h0, h1); check("   also calm across (<= 1.8) and tied, percent", 100 * u.like.mean(), l0, l1); check("   warm samples with a slope like that of C-19 (4.5 errors, same signs), percent", 100 * u.order.sum() / u.hot.sum(), o0, o1)
if "--figure" in sys.argv:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}); F, (u, y2, w) = plt.subplots(1, 3, figsize=(16.2, 4.9)); t = np.median(t3.X, 0); r = t3.Y - t3.P @ t[6:15].reshape(3, 3); src = np.isin(D3["id"], b.id.values)
    for k, c, l in ((~src, "#8a8a8a", "DESI stars"), (src, "#1f6fb4", "stars of Yuan et al.")): u.errorbar(r[k, 0], r[k, 1], xerr=D3["eV"][k], yerr=D3["ea"][k], fmt="o", ms=5, lw=.8, color=c, label=l)
    P = T.design(D3, 1); z = np.linspace(P[:, 3].min(), P[:, 3].max(), 2); sp = T.measure(D3)
    for j, (k, c, l) in enumerate((("V", "#c0562b", "line of sight"), ("al", "#1f6fb4", "along the stream"))): tt = T.spread(D3[k], D3[("eV", "ea")[j]], P)[1]; y2.errorbar(P[:, 3] + .02 * (2 * j - 1), D3[k] - P[:, :3] @ tt[:3], yerr=D3[("eV", "ea")[j]], fmt="os"[j], ms=5, lw=.8, color=c, label=l, alpha=.85); y2.plot(z, z * tt[3], color=c, lw=2)
    y2.axhline(0, color="#aaaaaa", lw=.8, zorder=0); y2.set(xlabel="place across the stream (degrees from its middle)", ylabel="speed relative to the stream (km/s)", ylim=(-28, 28)); y2.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.), ncol=2, fontsize=8.5)
    for a0, c, ls, l in ((T.mean_angle(tn, phi[phi < 14]), "#1a1a1a", "-", "other phase on the same orbit (first half)"), (T.mean_angle(en, phi[phi < 14]), "#c0562b", "--", "other energy (first half)")): z = np.array([-20, 20]) * np.cos(np.radians(a0)); u.plot(z, z * np.tan(np.radians(a0)), color=c, ls=ls, lw=1.6, label=l)
    u.set(xlabel="speed along the line of sight, relative to the stream (km/s)", ylabel="speed along the stream, relative (km/s)", xlim=(-28, 24), ylim=(-26, 28)); u.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.), ncol=2, fontsize=8.5)
    for k, c, mk, l in ((c1, "#1f6fb4", "o", "cluster, dark clumps in the halo"), (c0, "#7fb2d9", "^", "cluster, no clumps"), (dw, "#c0562b", "s", "dwarf galaxy"), (ha, "#e0a458", "D", "stars in a dark halo (Errani et al.)"), (ex, "#4c9a6a", "x", "cluster flown apart at birth")): w.scatter(M.sight[k], M.across[k], s=22, color=c, marker=mk, label=l, alpha=.85, lw=1.2 if mk == "x" else 0)
    r = S["C-19, all 47"]; w.errorbar(r["sight"][0], r["across"][0], xerr=[[r["sight"][0] - r["sight"][1]], [r["sight"][2] - r["sight"][0]]], yerr=[[r["across"][0] - r["across"][1]], [r["across"][2] - r["across"][0]]], fmt="*", ms=17, color="#1a1a1a", lw=2, label="C-19 (95%)", zorder=5); w.set(xlabel="spread along the line of sight (km/s)", ylabel="spread across the stream, on the sky (km/s)", xlim=(0, 22), ylim=(0, 14.5)); w.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1.), ncol=2, fontsize=8.5); F.tight_layout(); F.savefig(os.path.join(H, "figure1.png"), dpi=160)
print("ALL CHECKS PASSED" if not FAIL else "FAILED: %s" % FAIL); sys.exit(bool(FAIL))
