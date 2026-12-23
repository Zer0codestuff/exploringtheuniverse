"""Re-derives the numbers of this node from the tables in data/ (numpy, scipy, pandas, dynesty; about 10 minutes on 3 cores). Own code, independent of the search pipeline.
astrometry.csv  Gaia DR4 epoch astrometry merged per visit: along-scan position w [mas], error with a 0.02 mas floor, scan angle, parallax factors; t in Julian years from J2017.5 TCB
gaia_g.csv      Gaia G per transit
ground.csv.gz   nightly ASAS-SN and ZTF magnitudes [mmag] of each event star and of its comparison stars c00, c01, ... after subtraction of the median comparison star in every exposure
ground_series.csv  share = part of the light in the measuring aperture that comes from the star
Two options: one = one process instead of three, table = only the comparison with the DR4 event list (epochs and table values are downloaded).
Step 1 fits the lens to Gaia alone (positions and G). Step 2 asks how large the ground-based brightening is in units of that forecast, with one free level per camera; every comparison star gets the same fit."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys, numpy as np, pandas as pd, multiprocessing as mp
from scipy.optimize import least_squares
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"); a_, g_, z_, s_ = (pd.read_csv(f"{H}/{f}") for f in ("astrometry.csv", "gaia_g.csv", "ground.csv.gz", "ground_series.csv"))
START = {1823388856154896768: (.52, .37, .75, .26), 5913863963069914368: (-.51, .3, 2.1, .36), 4048964900863796992: (.28, .17, .33, .88), 1784457073519965824: (.2, .14, 3.3, .1), 1995583578305878528: (1.91, .11, 3.6, .25), 2934883545734923392: (1.69, .1, 3., .15), 6054502667204629760: (-.45, .1, 3.1, .1), 4092881048951298048: (1.04, .21, 2., .1)}
def sun(t, ra, dec):
    """Parallax factors east and north of the Earth, from the low-precision solar position (error below 0.001)."""
    d = t * 365.25 + 6392.875 + 0.; M = np.radians(357.528 + .9856003 * d); l = np.radians(280.460 + .9856474 * d) + np.radians(1.915) * np.sin(M) + np.radians(.02) * np.sin(2 * M); R = 1.00014 - .01671 * np.cos(M) - .00014 * np.cos(2 * M); o = np.radians(23.4393); X, Y, Z = R * np.cos(l), R * np.sin(l) * np.cos(o), R * np.sin(l) * np.sin(o); a, b = np.radians(ra), np.radians(dec); return -X * np.sin(a) + Y * np.cos(a), -X * np.sin(b) * np.cos(a) - Y * np.sin(b) * np.sin(a) + Z * np.cos(b)
POS = {1823388856154896768: (299.654683, 20.551126), 5913863963069914368: (259.295355, -61.303248), 4048964900863796992: (273.017395, -31.530315), 1784457073519965824: (322.632070, 17.535104), 1995583578305878528: (348.655194, 53.762422), 2934883545734923392: (108.678183, -16.977664), 6054502667204629760: (184.5621, -62.377863), 4092881048951298048: (277.149072, -19.443036)}
def u(q, t, E, N): x = (t - q[0]) / np.exp(q[1]); p = np.hypot(q[3], q[4]) + 1e-12; h = np.arctan2(q[3], q[4]); S, C = np.sin(h), np.cos(h); return x * S + q[2] * C - p * E, x * C - q[2] * S - p * N   # source minus lens in Einstein radii; q3, q4 = parallax vector
def mag(q, t, E, N): x, y = u(q, t, E, N); z = x * x + y * y; return 2500 * np.log10((z + 2) / np.sqrt(z * (z + 4)))
def job(s):
    a, g = a_[a_.source_id == s], g_[g_.source_id == s]; t, S, C, w, e = a.t.values, np.sin(a.scan_angle.values), np.cos(a.scan_angle.values), a.w.values, a.sigma.values; X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]); G = 1e3 * (g.mag.median() - g.mag.values); eg = 1e3 * g.err.values; tg, Eg, Ng = g.t.values, g.pE.values, g.pN.values; ok = np.ones(len(G), bool); out = [f"\n{s}"]
    def lin(*c): X = np.column_stack([X5, *c]) / e[:, None]; b = np.linalg.lstsq(X, w / e, rcond=None)[0]; return w / e - X @ b, b, X
    def shift(q): x, y = u(q, t, a.pE.values, a.pN.values); return (S * x + C * y) / (x * x + y * y + 2)
    def ph(q): y = G - mag(q, tg, Eg, Ng); return ((y - np.average(y[ok], weights=eg[ok] ** -2)) / eg)
    def fun(q): r, b, _ = lin(shift(q)); r = r if b[-1] > 0 else lin()[0]; return np.concatenate([r, np.clip(ph(q), -30, 30) * ok])
    best = None; q0 = START[s]
    for it in range(2):
        for sg in (1, -1):
            for h in np.arange(0, 6.2, .785):
                try: r = least_squares(fun, [q0[0], np.log(q0[1]), sg * q0[2], q0[3] * np.sin(h), q0[3] * np.cos(h)], x_scale=[.02, .1, .1, .1, .1], bounds=([-3.2, np.log(.01), -8, -3, -3], [2.8, 1.1, 8, 3, 3]), max_nfev=100)
                except np.linalg.LinAlgError: continue
                if lin(shift(r.x))[1][-1] > 0 and (best is None or r.cost < best.cost): best = r
        if it == 0: ok = np.abs(ph(best.x)) < 5; best = None
    q = best.x; r, b, X = lin(shift(q)); er = np.sqrt(np.linalg.inv(X.T @ X)[-1, -1]); o = np.argsort(tg); D = np.interp(t, tg[o], mag(q, tg, Eg, Ng)[o]); vis = np.round(tg * 365.25); flat = np.sum(((G - np.average(G[ok], weights=eg[ok] ** -2)) / eg)[ok] ** 2); T = tg / 3; P5 = np.stack([T ** i for i in range(6)], 1) / eg[:, None]; qu = np.sum((G / eg - P5 @ np.linalg.lstsq(P5[ok], (G / eg)[ok], rcond=None)[0])[ok] ** 2)
    out.append("  Gaia: %d visits. Position chi2: no lens %.1f, brightening neighbour %.1f, lens %.1f; theta_E %.2f +- %.2f mas. G chi2 (%d points): constant %.0f, quintic %.0f, lens %.0f. t0 %.3f, tE %.0f d, |u0| %.2f, peak %.0f mmag" % (len(t), np.sum(lin()[0] ** 2), np.sum(lin(D * S, D * C)[0] ** 2), np.sum(r ** 2), b[-1], er, ok.sum(), flat, qu, np.sum(ph(q)[ok] ** 2), 2017.5 + q[0], np.exp(q[1]) * 365.25, abs(q[2]), mag(q, np.linspace(-3, 3, 2000), 0, 0).max() if np.hypot(q[3], q[4]) < .02 else mag(q, tg, Eg, Ng).max()))
    import dynesty
    lo = np.array([q[0] - .3, q[1] - 1, -5, -2, -2]); hi = np.array([q[0] + .3, q[1] + 1, 5, 2, 2])
    def ll(x): z, bb, Y = lin(shift(x)); iv = np.linalg.inv(Y.T @ Y)[-1, -1]; return -.5 * (np.sum(z ** 2) + np.sum(ph(x)[ok] ** 2)) + .5 * np.log(iv) - (0 if bb[-1] > 0 else 50), np.array([bb[-1], np.sqrt(iv)])
    n = dynesty.NestedSampler(ll, lambda x: lo + x * (hi - lo), 5, nlive=400, sample="rwalk", walks=40, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.3, print_progress=False); R = n.results; p = np.exp(R.logwt - R.logz[-1]); rg = np.random.default_rng(2); i = rg.choice(len(p), 5000, p=p / p.sum()); Q = R.samples[i]; th = np.abs(R.blob[i, 0] + R.blob[i, 1] * rg.normal(size=5000)); pi = np.hypot(Q[:, 3], Q[:, 4]); f = lambda x: "%.2f (%.2f to %.2f)" % tuple(np.quantile(x, [.5, .16, .84])); out.append("  Posterior: theta_E %s mas, parallax piE %s, lens mass %s solar, relative motion %s mas/yr" % (f(th), f(pi), f(th / 8.144 / pi), f(th / np.exp(Q[:, 1])))); AA = []
    for lab, z in z_[z_.source_id == s].groupby("series"):
        sh = s_[(s_.source_id == s) & (s_.series == lab)].share.iloc[0]; tt = z.t.values; m = mag(q, tt, *sun(tt, *POS[s])); L = 2500 * np.log10(sh * (10 ** (m / 2500) - 1) + 1); cam = pd.get_dummies(z.camera).values.astype(float); cam = cam[:, cam.sum(0) > 8]; use = cam.sum(1) > 0; Y = np.column_stack([-L, cam]); W = np.sqrt(np.minimum(z.n.values, 4.)); C_ = [c for c in z if c == "star" or c[0] == "c" and c[1:].isdigit()]
        def amp(y):
            k = np.isfinite(y) & use & (np.abs(y) < 700)
            for _ in range(6): c = np.linalg.lstsq(Y[k] * W[k, None], y[k] * W[k], rcond=None)[0]; v = (y - Y @ c) * W; k = np.isfinite(y) & use & (np.abs(v) < 4 * 1.4826 * np.median(np.abs(v[k])))
            return c[0], np.sqrt(np.linalg.pinv((Y[k] * W[k, None]).T @ (Y[k] * W[k, None]))[0, 0]) * v[k].std()
        def slide(y):   # forecast moved in time by up to 2 yr either way, amplitude free: which date do the ground-based data prefer?
            D_ = np.arange(-2, 2.01, .1); k = np.isfinite(y) & use & (np.abs(y) < 700); H_ = []; sc_ = None
            for d in sorted(D_, key=abs): m_ = mag(np.r_[q[0] + d, q[1:]], tt, *sun(tt, *POS[s])); A = np.column_stack([-2500 * np.log10(sh * (10 ** (m_ / 2500) - 1) + 1), cam]) * W[:, None]; c = np.linalg.lstsq(A[k], (y * W)[k], rcond=None)[0]; v = (y * W - A @ c)[k]; sc_ = sc_ or 1.4826 * np.median(np.abs(v)); H_.append((np.minimum((v / sc_) ** 2, 25).sum() if c[0] > 0 else np.inf, d))
            b_ = min(H_); near = [d for x, d in H_ if x < b_[0] + 4]; return b_[1], min(near), max(near)
        am, ew = amp(z.star.values.astype(float)); N = np.array([amp(z[c].values.astype(float))[0] for c in C_[1:] if z[c].notna().mean() > .4]); sc = (np.quantile(N, .84) - np.quantile(N, .16)) / 2 if len(N) >= 8 else np.nan; ee = np.nanmax([ew, sc]); AA.append((am, ee)); out.append("  %-9s %4d nights, forecast peak in the data %5.1f mmag: brightening %.2f +- %.2f of the forecast (formal %.2f); comparison stars at least as high: %d of %d" % (lab, len(z), L.max(), am, ee, ew, (N >= am).sum(), len(N)))
        if am > 2.5 * ee: out.append("             date: the ground-based data prefer the forecast moved by %+.1f yr (%+.1f to %+.1f, chi2 within 4 of the best; -2 to +2 yr tried)" % slide(z.star.values.astype(float)))
    if AA: v, e_ = np.array(AA).T; W_ = e_ ** -2.; out.append("  ALL ground-based data: %.2f +- %.2f of the forecast" % ((v * W_).sum() / W_.sum(), W_.sum() ** -.5))
    return "\n".join(out)
def raw(kind, s):
    """Epoch product of one star from the Gaia archive."""
    import io, time, zipfile, requests
    for i in range(6):
        try: z = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE=kind, DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content)); return pd.read_csv(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith(".csv")))), low_memory=False)
        except (requests.RequestException, zipfile.BadZipFile): time.sleep(5 * 2 ** i)
    raise RuntimeError("Gaia archive does not answer")
KNOWN = (5842035376687579904, 4504428594756839168, 5882451358234169984, 4042375841302532608, 5835099485607694848, 5230425299224777088)          # the six of our 16 stars that are in the DR4 event list
def known(d):
    """Einstein radius of one DR4 table event refitted here from raw epochs (positions + G), beside the table's own value. d: row of gaiadr4.vari_microlensing joined with the position, fetched below."""
    s = int(d["source_id"]); A = lambda v: np.array([np.nan if x.strip().lower() in ("nan", "null", "") else float(x) for x in str(v).strip("()[] ").split(",")]); Y = 365.25 * 86400e9; R, bad = [], set()
    for r in raw("EPOCH_ASTROMETRY", s).itertuples():
        if str(r.multipeak).lower() == "true" or str(r.blended).lower() == "true": bad.add(int(r.transit_id)); continue
        if (int(r.transit_proc_flags) >> 15) & 1 or not np.isfinite(r.obs_time_bary_corr): continue
        w, e, h, T = A(r.centroid_pos_al), A(r.centroid_pos_error_al), A(r.scan_pos_angle), A(r.obs_time_tcb); fl = np.nan_to_num(A(r.ccd_proc_flags), nan=32).astype(int); k = np.isfinite(w * e * h * T) & (e > 0) & ((fl & 1056) == 0) & np.isin(fl & 15, (0, 4, 9)); k[0] = False
        if k.sum() < 3: continue
        w, e, h, T = w[k], e[k], np.radians(h[k]), T[k]; m = np.median(w); j = np.abs(w - m) < 4 * np.maximum(1.4826 * np.median(np.abs(w - m)), e); W = e[j] ** -2.; b = np.average(w[j], weights=W); c = max(np.sum((w[j] - b) ** 2 * W) / max(j.sum() - 1, 1), 1); R.append(((np.average(T[j], weights=W) + r.obs_time_bary_corr) / Y - 7.5, np.arctan2(np.sin(h[j]).mean(), np.cos(h[j]).mean()), b, c / W.sum() + .06 ** 2, r.parallax_factor_al))
    a = np.array(sorted(R)); v = np.zeros(len(a), int); f = 0
    for i in range(1, len(a)): v[i] = v[i - 1] + (a[i, 0] - a[i - 1, 0] > .004 or abs((a[i, 1] - a[f, 1] + np.pi) % (2 * np.pi) - np.pi) > .07); f = i if v[i] != v[i - 1] else f
    W = 1 / a[:, 3]; n = np.bincount(v, W); g = lambda x: np.bincount(v, W * x) / n; th = np.arctan2(g(np.sin(a[:, 1])), g(np.cos(a[:, 1]))); t, S, C, w, e, F = g(a[:, 0]), np.sin(th), np.cos(th), g(a[:, 2]), n ** -.5, g(a[:, 4]); X5 = np.column_stack([S, C, F, t * S, t * C]); E, N = sun(t, d["ra"], d["dec"])
    p = raw("EPOCH_PHOTOMETRY", s); p = p[~p.transit_id.isin(bad)]; num = lambda c: pd.to_numeric(p[c], errors="coerce").values; tg = num("g_obs_time"); tg = tg / 365.25 - 7.5 if np.nanmedian(tg) < 1e5 else tg / Y - 7.5; mg, eg = 1e3 * num("g_mag"), 1085.7 / num("g_flux_over_error"); k = np.isfinite(tg * mg * eg); tg, mg, eg = tg[k], mg[k], np.hypot(eg[k], 4.); Eg, Ng = sun(tg, d["ra"], d["dec"])
    def lin(q): x, y = u(q, t, E, N); X = np.column_stack([X5, (S * x + C * y) / (x * x + y * y + 2)]) / e[:, None]; b = np.linalg.lstsq(X, w / e, rcond=None)[0]; return w / e - X @ b, b, X
    fs = lambda q: 1 / (1 + np.exp(-q[5]))                                                                                                # share of the light that belongs to the star (blending)
    def ph(q): y = mg + 2500 * np.log10(1 + fs(q) * (10 ** (mag(q, tg, Eg, Ng) / 2500) - 1)); return (y - np.average(y, weights=eg ** -2)) / eg
    best = None; t0, te, u0 = d["paczynski0_tmax"], d["paczynski0_te"], abs(d["paczynski0_u0"]); t0 = (t0 - 2457936.875 if t0 > 2e6 else t0 - 7.5 * 365.25) / 365.25
    for lt in (te, 1.6 * te):
        for sg in (1, -1):
            for h in np.arange(0, 6.2, .785):
                for bl in (5., 0.):
                    try: r = least_squares(lambda q: np.r_[lin(q)[0], ph(q)], [t0, np.log(lt / 365.25), sg * max(u0, .05), .1 * np.sin(h), .1 * np.cos(h), bl], x_scale=[.02, .1, .1, .1, .1, 1], loss="soft_l1", bounds=([-3.5, np.log(.005), -8, -3, -3, -4], [3, 1.5, 8, 3, 3, 8]), max_nfev=150)
                    except np.linalg.LinAlgError: continue
                    if lin(r.x)[1][-1] > 0 and (best is None or r.cost < best.cost): best = r
    r, b, X = lin(best.x); c = (r ** 2).sum() / (len(t) - 6); return "| %d | %.2f +/- %.2f | %.2f +/- %.2f | %.1f sigma | our position chi2 %.0f for %d visits; table chi2 per degree of freedom %.1f |" % (s, b[-1], np.linalg.inv(X.T @ X)[-1, -1] ** .5 * max(c, 1) ** .5, d["paczynski3_einstein_radius"], d["paczynski3_einstein_radius_error"], abs(b[-1] - d["paczynski3_einstein_radius"]) / np.hypot(np.linalg.inv(X.T @ X)[-1, -1] ** .5 * max(c, 1) ** .5, d["paczynski3_einstein_radius_error"]), (r ** 2).sum(), len(t), d["paczynski3_chi2_dof"])
def table():
    import io, time, requests
    q = "SELECT m.source_id, s.ra, s.dec, m.paczynski0_tmax, m.paczynski0_te, m.paczynski0_u0, m.paczynski3_einstein_radius, m.paczynski3_einstein_radius_error, m.paczynski3_chi2_dof FROM gaiadr4.vari_microlensing AS m JOIN gaiadr4.gaia_source AS s ON s.source_id = m.source_id WHERE m.source_id IN (%s)" % ",".join(map(str, KNOWN))
    for k in range(20):  # the archive answers 503 during its short outages
        r = requests.get("https://gea.esac.esa.int/tap-server/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
        if r.status_code != 503: break
        time.sleep(60)
    r.raise_for_status(); d = pd.read_csv(io.StringIO(r.text)); assert sorted(d.source_id) == sorted(KNOWN); return [x.to_dict() | {"source_id": int(i)} for i, (_, x) in zip(d.source_id, d.iterrows())]
if __name__ == "__main__":
    N_ = [int(v) for v in sys.argv[1:] if v.isdigit()]; P_ = 1 if "one" in sys.argv else 3
    with mp.get_context("spawn").Pool(P_) as p:
        if "table" not in sys.argv:
            for x in p.imap(job, N_ or list(START)): print(x, flush=True)
        if not N_:
            print("\nKnown events, Einstein radius in mas, both values matched by source_id\n| Star | Refit here | gaiadr4.vari_microlensing | Difference | Fit quality |\n|---|---|---|---|---|", flush=True)
            for x in p.imap(known, table()): print(x, flush=True)
