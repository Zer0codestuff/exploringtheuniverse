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
START = {6094197820076279936: (-1.684, 0.238, 0.08, 0.36), 2073925602873279616: (0.141, 0.06, 0.07, 1.0), 4201161465044088576: (0.434, 0.082, 1.91, 1.5), 3080710501610459776: (1.205, 0.142, 0.78, 0.5), 4050585104314985600: (0.644, 0.137, 1.25, 0.22)}
def sun(t, ra, dec):
    """Parallax factors east and north of the Earth, from the low-precision solar position (error below 0.001)."""
    d = t * 365.25 + 6392.875 + 0.; M = np.radians(357.528 + .9856003 * d); l = np.radians(280.460 + .9856474 * d) + np.radians(1.915) * np.sin(M) + np.radians(.02) * np.sin(2 * M); R = 1.00014 - .01671 * np.cos(M) - .00014 * np.cos(2 * M); o = np.radians(23.4393); X, Y, Z = R * np.cos(l), R * np.sin(l) * np.cos(o), R * np.sin(l) * np.sin(o); a, b = np.radians(ra), np.radians(dec); return -X * np.sin(a) + Y * np.cos(a), -X * np.sin(b) * np.cos(a) - Y * np.sin(b) * np.sin(a) + Z * np.cos(b)
POS = {6094197820076279936: (np.float64(211.28948), np.float64(-47.859703)), 2073925602873279616: (np.float64(300.745216), np.float64(38.927468)), 4201161465044088576: (np.float64(288.276343), np.float64(-9.417405)), 3080710501610459776: (np.float64(118.827051), np.float64(-3.458204)), 4050585104314985600: (np.float64(273.35011), np.float64(-29.004575))}
APP = {6094197820076279936: -1.684, 2073925602873279616: 0.141, 4201161465044088576: 0.2825, 3080710501610459776: 1.205, 4050585104314985600: 0.616}          # apparent peak, reference time of the joint fit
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
def known(d):
    """Einstein radius refitted from raw epochs downloaded now (positions + G, blending free): checks the tables in data/. d: start values."""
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
    r, b, X = lin(best.x); c = (r ** 2).sum() / (len(t) - 6); return "%d  fresh epochs: theta_E %.2f +- %.2f mas (source share of the light %.2f), position chi2 %.0f for %d visits" % (s, b[-1], np.linalg.inv(X.T @ X)[-1, -1] ** .5 * max(c, 1) ** .5, fs(best.x), (r ** 2).sum(), len(t))
def joint(k):
    """Step 3: Gaia positions, Gaia G and the ground-based nights fitted together (every camera with free source and blend flux). blend = 0: all light in Gaia's G is the lensed star; blend = 1: free share g = other light / star, 0 to 3. Geocentric frame at the apparent peak."""
    import dynesty
    s, blend = k; a, g = a_[a_.source_id == s], g_[g_.source_id == s]; tr = APP[s]; h = 1 / 365.25; F0 = lambda x: np.array(sun(np.atleast_1d(x), *POS[s])); c0, v0 = F0(tr), (F0(tr + h) - F0(tr - h)) / (2 * h); rel = lambda x: F0(x) - c0 - v0 * (np.atleast_1d(x) - tr)
    t, S, C, w, e = a.t.values, np.sin(a.scan_angle.values), np.cos(a.scan_angle.values), a.w.values, a.sigma.values; X5 = np.column_stack([S, C, a.parallax_factor, t * S, t * C]) / e[:, None]; Qr, _ = np.linalg.qr(X5); y0 = w / e; y0 = y0 - Qr @ (Qr.T @ y0); da = rel(t); D = [("G", g.t.values, g.mag.values, np.hypot(g.err.values, .003), rel(g.t.values))]
    for (lab, cam), z in z_[z_.source_id == s].groupby(["series", "camera"]):
        z = z[np.isfinite(z.star) & (np.abs(z.t - tr) < 2.)]
        if (np.abs(z.t - tr) < 2 * START[s][1]).sum() > 5: D.append((lab, z.t.values, z.star.values / 1e3, .05 / np.sqrt(np.minimum(z.n.values, 4.)), rel(z.t.values)))
    def xy(q, x, d): p = np.hypot(q[3], q[4]) + 1e-12; nE, nN = q[4] / p, q[3] / p; ta = (x - tr - q[0] * h) / np.exp(q[1]) + q[3] * d[1] + q[4] * d[0]; b = q[2] - d[1] * q[4] + d[0] * q[3]; X, Y = -(ta * nE + b * nN), -(ta * nN - b * nE); r2 = X * X + Y * Y; return X, Y, r2, (r2 + 2) / np.sqrt(r2 * (r2 + 4))
    sc = np.ones(len(D)); bl = lambda q: abs(q[5]) if blend else 0.
    def ph(q):
        o = []
        for i, (lab, x, m, em, d) in enumerate(D):
            A = xy(q, x, d)[3]; f = 10 ** (-.4 * (m - np.median(m))); W = 1 / (f * .921 * em * sc[i])
            if lab == "G": B = (A + bl(q)) / (1 + bl(q)); o.append((f - B * (B * f * W * W).sum() / (B * B * W * W).sum()) * W)
            else: M = np.column_stack([A, np.ones(len(A))]) * W[:, None]; N_ = M.T @ M; o.append(f * W - M @ np.linalg.solve(N_ + 1e-9 * np.eye(2) * np.trace(N_), M.T @ (f * W)))
        return o
    def pos(q): X, Y, r2, A = xy(q, t, da); d = (S * X + C * Y) / (r2 + 2) * A / (A + bl(q)) / e; d = d - Qr @ (Qr.T @ d); n = d @ d; return y0 @ d / n, n ** -.5
    full = lambda q: np.concatenate([np.clip(np.concatenate(ph(q)), -6, 6), [min(pos(q)[0] / pos(q)[1], 0.)], y0 - 0 * y0]); best = None
    for rd in range(3):
        L = [best.x] if rd else [[0., np.log(START[s][1]) + dl, sg * u0, p * np.cos(x), p * np.sin(x), .1] for sg in (1, -1) for p in (.1, .6, 1.8) for x in np.arange(0, 6.2, .785) for dl in (0., .5) for u0 in (.1, .5, 1.2)]; best = None
        for q0 in L:
            r = least_squares(lambda q: np.concatenate(ph(q)), q0, x_scale=[1, .1, .1, .1, .1, .1], loss="soft_l1", max_nfev=80)
            if best is None or r.cost < best.cost: best = r
        sc = sc * np.array([max(1.4826 * np.median(np.abs(x)), .2) for x in ph(best.x)])
    OUT = []
    for sg in (1, -1):
        L = [r for r in (least_squares(lambda q: np.concatenate(ph(q)), [best.x[0], best.x[1], sg * abs(best.x[2]), p * np.cos(x), p * np.sin(x), best.x[5]], x_scale=[1, .1, .1, .1, .1, .1], loss="soft_l1", max_nfev=120) for p in (.1, .6, 1.8) for x in np.arange(0, 6.2, .785)) if r.x[2] * sg > 0]
        if not L: continue
        r = min(L, key=lambda r: r.cost); cv = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac))); lo, hi = r.x - 10 * cv, r.x + 10 * cv; lo[2], hi[2] = (max(lo[2], 0), hi[2]) if sg > 0 else (lo[2], min(hi[2], 0)); lo[3:5] = np.maximum(lo[3:5], -4); hi[3:5] = np.minimum(hi[3:5], 4); lo[1] = max(lo[1], np.log(.01)); hi[1] = min(hi[1], np.log(3.)); lo[5], hi[5] = 0., 3.; nd = 6 if blend else 5
        def ll(x): q = np.r_[x, 0.][:6]; th, se = pos(q); return -.5 * sum(np.minimum(z * z, 16).sum() for z in ph(q)) + .5 * (th / se) ** 2 + np.log(se) - (0 if th > 0 else .5 * (th / se) ** 2 + 3.), np.array([th, se])
        n = dynesty.NestedSampler(ll, lambda x: lo[:nd] + x * (hi - lo)[:nd], nd, nlive=300, sample="rslice", slices=5, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.2, print_progress=False); R = n.results; OUT.append((R.logz[-1] + np.log((hi - lo)[:nd]).sum(), R))
    lz = np.array([x[0] for x in OUT]); pz = np.exp(lz - lz.max()); pz /= pz.sum(); rg = np.random.default_rng(2); Q, B = [], []
    for z, (_, R) in zip(pz, OUT): p = np.exp(R.logwt - R.logz[-1]); i = rg.choice(len(p), int(round(8000 * z)), p=p / p.sum()); Q.append(R.samples[i]); B.append(R.blob[i])
    Q, B = np.concatenate(Q), np.concatenate(B); th = np.abs(B[:, 0] + B[:, 1] * rg.normal(size=len(B))); pi = np.hypot(Q[:, 3], Q[:, 4]); f = lambda x: "%.2f (%.2f to %.2f)" % tuple(np.quantile(x, [.5, .16, .84]))
    return "%d  %-15s peak %.3f, tE %s d, |u0| %s, piE %s, theta_E %s mas, mass %s solar (95%%: %.2f to %.2f)%s" % (s, "blending free:" if blend else "no blending:", 2017.5 + tr + np.median(Q[:, 0]) * h, f(np.exp(Q[:, 1]) / h), f(np.abs(Q[:, 2])), f(pi), f(th), f(th / 8.144 / pi), *np.quantile(th / 8.144 / pi, [.025, .975]), ", g %s" % f(Q[:, 5]) if blend else "")
if __name__ == "__main__":
    N_ = [int(v) for v in sys.argv[1:] if v.isdigit()] or list(START); P_ = 1 if "one" in sys.argv else 3
    with mp.get_context("spawn").Pool(P_) as p:
        if "joint" not in sys.argv:
            print("Steps 1 and 2: Gaia alone, and its forecast against the ground-based data", flush=True)
            for x in p.imap(job, N_): print(x, flush=True)
        print("\nStep 3: everything together", flush=True)
        for x in p.imap(joint, [(s, b) for s in N_ for b in (0, 1)]): print(x, flush=True)
        if "joint" not in sys.argv:
            print("\nStep 4: Einstein radius from epochs downloaded now", flush=True)
            for x in p.imap(known, [dict(source_id=s, ra=POS[s][0], dec=POS[s][1], paczynski0_tmax=(START[s][0] + 7.5) * 365.25, paczynski0_te=START[s][1] * 365.25, paczynski0_u0=START[s][2]) for s in N_]): print(x, flush=True)
