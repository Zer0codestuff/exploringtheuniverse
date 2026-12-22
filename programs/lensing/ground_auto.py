"""Automatic ground-based confirmation of new events: Gaia-only fit -> forecast -> ASAS-SN V and g, ZTF g and r with comparison stars, one amplitude, and the time-slide test (code of nodes/position-led-microlensing-dr4/verify.py).
ground_auto.py get|run|all source_id ...   (or --file list.txt)   data/lensing/auto/<source_id>/{stars.csv, asn_*, ztf_*, astrometry.csv, gaia_g.csv, ground.csv.gz, result.txt}
NASN comparison stars from ASAS-SN (2 requests each, public limit 500 a day, 30 a minute; the count of the day is kept in data/lensing/auto/asn_requests.csv) and NZTF from ZTF. OGLE and ATLAS need a permission or an account and are not used."""
import sys, os, time, json, glob, importlib.util, requests, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); os.chdir(R); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; sys.dont_write_bytecode = True
from gdr4 import tap
O = "data/lensing/auto"; NASN, NZTF = int(os.environ.get("NASN", 14)), int(os.environ.get("NZTF", 30)); B = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"; Z = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"; LIM = int(os.environ.get("ASNLIM", 450))
def used():
    f = O + "/asn_requests.csv"; return int((pd.read_csv(f, header=None)[0] > time.time() - 86400).sum()) if os.path.exists(f) else 0
def blocked():
    f = O + "/asn_blocked_until"; return os.path.exists(f) and float(open(f).read()) > time.time()
def get(u, pause, **k):
    for i in range(4):
        if u.startswith(B): open(O + "/asn_requests.csv", "a").write(f"{time.time():.0f}\n")
        try: r = requests.get(u, timeout=90, **k)
        except requests.RequestException: time.sleep(20 * (i + 1)); continue
        time.sleep(pause)
        if r.status_code == 429 and float(r.headers.get("Retry-After", 0)) > 300: open(O + "/asn_blocked_until", "w").write(str(time.time() + float(r.headers["Retry-After"]))); print("ASAS-SN daily limit reached: no request before", r.headers["Retry-After"], "s", flush=True); return None
        if r.status_code == 429: time.sleep(min(90, float(r.headers.get("Retry-After", 30)))); continue
        return r
def fetch(s):
    o = f"{O}/{s}"; os.makedirs(o, exist_ok=True); f = o + "/stars.csv"
    if not os.path.exists(f) or len(pd.read_csv(f)) < 10:
        t = tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,bp_rp AS col FROM gaiadr4.gaia_source WHERE source_id={s}").iloc[0]; col = t.col if np.isfinite(t.col) else 1.
        for w in (.5, 1., 1.5):
            g = tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,bp_rp AS col,phot_g_mean_flux_over_error AS fe,phot_g_n_obs AS nobs,ruwe,DISTANCE(POINT({t.ra},{t.dec}),POINT(ra,dec)) AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({t.ra},{t.dec},{.4 * w})) AND phot_g_mean_mag BETWEEN {t.gm - .5 * w} AND {t.gm + .5 * w} AND bp_rp BETWEEN {col - .5 * w} AND {col + .5 * w}")
            g["rms"] = 1.0857 / g.fe * np.sqrt(g.nobs); c = g[(g.rms < .012) & (g.ruwe < 1.3) & (g.source_id != s)].sort_values("sep").head(NZTF)
            if len(c) >= max(NASN, .6 * NZTF): break
        pd.concat([pd.DataFrame([dict(t, sep=0., source_id=int(s))]), c]).to_csv(f, index=False)
    q = pd.read_csv(f); absent = False
    for i, x in enumerate(q.itertuples()):
        p = f"{o}/asn_{x.source_id}.csv"
        if i <= NASN and not absent and not blocked() and not os.path.exists(p) and used() < LIM:
            r = get(f"{B}gaia/dr3/{x.source_id}", 4); m = r.json().get("matches", []) if r is not None and r.ok else []
            if m:
                r = get(f"{B}{m[0]['star_id']}/lc?format=csv", 4)
                if r is not None and r.ok: open(p, "w").write(r.text)
            elif i == 0 and r is not None and r.ok: absent = True                      # the star itself is not in ASAS-SN (a refused request is not an absence)
        p = f"{o}/ztf_{x.source_id}.json"
        if x.dec > -30 and not os.path.exists(p):
            r = get(Z, 1, params=dict(ra=x.ra, dec=x.dec, radius_arcsec=1.5))
            if r is not None and r.ok: open(p, "w").write(r.text)
    print(s, "G %.2f" % q.gm[0], "dec %.1f" % q.dec[0], len(glob.glob(o + "/asn_*")), "ASAS-SN,", len(glob.glob(o + "/ztf_*")), "ZTF files; ASAS-SN requests today", used(), flush=True)
def row(s):
    """Row of the star in the joint-fit tables (second pass first). Only the files of its sky region are read."""
    import phot
    for d in ("jc", "ja20"):
        F = [f for f in (os.listdir(f"{R}/data/lensing/{d}") if os.path.isdir(f"{R}/data/lensing/{d}") else []) if phot.span(f.split("_")[0])[0] <= int(s) < phot.span(f.split("_")[0])[1]]
        for f in F:
            x = pd.read_parquet(f"{R}/data/lensing/{d}/{f}", filters=[("source_id", "==", int(s))])
            if len(x) and np.isfinite(x.p_c.iloc[0]): return x.iloc[0]
def export(s):
    """Gaia tables of one star: astrometry.csv, gaia_g.csv."""
    import store, lc, ofit, ephem, chan_a, indep_fit as I
    o = f"{O}/{s}"; os.makedirs(o, exist_ok=True); h = row(s); d, src = store.load(h.file); i = int(h.i); v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*lc.get([int(s)])[int(s)], bad); ra, de = src.ra0[i], src.dec0[i]; V = ofit.visits(v, 0.); red = max(1., h.p_ca / (h.s_nt - 10)); t, th, y, e, _, fw, pE, pN = V[:8]; E, N = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); noise = h.p_noise * max(1., h.p_cp / (h.nph - 4)) ** .5
    a = pd.DataFrame(dict(source_id=int(s), t=t, scan_angle=th, w=y, sigma=np.hypot(e * red ** .5, .02), parallax_factor=fw, pE=pE, pN=pN)); gg = pd.DataFrame(dict(source_id=int(s), t=tp, mag=m, err=np.hypot(noise, .0005), pE=E, pN=N)); a.to_csv(o + "/astrometry.csv", index=False); gg.to_csv(o + "/gaia_g.csv", index=False)
    return a, gg, h, ra, de
def run(s):
    import indep_fit as I
    o = f"{O}/{s}"; a, gg, h, ra, de = export(s)
    g = pd.read_csv(o + "/stars.csv").drop_duplicates("source_id").set_index("source_id"); q = g.loc[int(s)]; col = q.col if np.isfinite(q.col) else 1.; vm = q.gm + .0270 - .0142 * col + .2156 * col ** 2 - .0143 * col ** 3; gm = vm + .35 * (col - .3) + .02; L, sh = [], []
    def add(T, lab, share):
        P = pd.DataFrame(T); P = P[P[int(s)].notna()]; P = P.loc[:, P.notna().mean() > (.5 if lab[0] == "A" else .4)]; P = P[[int(s)] + [c for c in P if c != int(s)]]; cam = P.index.get_level_values(0).values.astype(str); M = P.values * 1e3
        for c in np.unique(cam): k = cam == c; M[k] -= np.nanmedian(M[k], 0)
        if M.shape[1] > 3: cm = np.nanmedian(M[:, 1:], 1); M = M - np.where(np.isfinite(cm), cm, 0)[:, None]
        z = pd.DataFrame(M, columns=["star"] + ["c%02d" % j for j in range(M.shape[1] - 1)]); z["t"] = P.index.get_level_values(1).values; z["camera"] = cam; z["night"] = z.t.round(); w = z.groupby(["camera", "night"]); x = w.median(); x["n"] = w.size(); x["t"] = x.t / 365.25; x = x.reset_index().drop(columns="night"); x.insert(0, "series", lab); x.insert(0, "source_id", int(s)); L.append(x); sh.append((int(s), lab, share, len(x), M.shape[1] - 1))
    for b, ex in (("V", vm), ("g", gm)):
        T = I.asn(o, b)
        if int(s) in T: add(T, "ASAS-SN " + b, float(np.clip(10 ** (-.4 * (ex - T[int(s)].median())), .05, 1)))
    for b in ("zg", "zr"):
        T = I.ztf(o, b)
        if int(s) in T: add(T, "ZTF " + b[1], 1.)
    f = importlib.util.spec_from_file_location("V", R + "/nodes/position-led-microlensing-dr4/verify.py"); W = importlib.util.module_from_spec(f); f.loader.exec_module(W)
    W.a_, W.g_ = a, gg; W.z_ = pd.concat(L) if L else pd.DataFrame(dict(source_id=[], series=[])); W.s_ = pd.DataFrame(sh, columns="source_id series share nights comparison_stars".split()); W.START = {int(s): (float(np.clip(h.p_t0, -3.19, 2.79)), float(np.clip(h.p_tE, .011, 2.9)), min(abs(h.p_u0), 7.9), min(h.p_piE, 2.9))}; W.POS = {int(s): (ra, de)}
    if L: W.z_.to_csv(o + "/ground.csv.gz", index=False); W.s_.to_csv(o + "/ground_series.csv", index=False)
    r = W.job(int(s)); r += "\n  " + ("no ground-based series" if not L else "; ".join("%s: %d nights, share %.2f" % (x[1], x[3], x[2]) for x in sh)); open(o + "/result.txt", "w").write(r); print(r, flush=True)
if __name__ == "__main__":
    os.makedirs(O, exist_ok=True); ids = open(sys.argv[3]).read().split() if sys.argv[2] == "--file" else sys.argv[2:]
    for s in ids:
        for step, fn in (("get", fetch), ("run", run)):
            if sys.argv[1] in (step, "all"):
                try: fn(int(s))
                except Exception as e: print(s, step, repr(e)[:300], flush=True)
