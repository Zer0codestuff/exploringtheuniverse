"""Independent check of the masses of four 'ultradense' asteroids: Polyhymnia, Ludmilla, Atala, De Sitter.
Part 1 (raw data, own integrator, about 1 hour with empty cache): for the leading test asteroids it downloads the Gaia DR4 epochs (ESA archive), all ground CCD astrometry
(Minor Planet Center) and the orbits of the perturbers (JPL Horizons), integrates each test asteroid from 1995 to 2026 with scipy and solves for the mass of the asteroid it passed.
Part 2: rebuilds the published masses and densities from the per-asteroid table (mass_equations.npz).
Shares no code with the pipeline that made the result. Needs numpy, scipy, pandas, requests, jplephem, astropy, pyerfa. Run: python verify.py [--table] [--body 33]"""
import os, sys, io, json, time, re, numpy as np, pandas as pd, requests, erfa
from scipy.integrate import solve_ivp
H = os.path.dirname(os.path.abspath(__file__)) + "/"; K = H + "cache/"; os.makedirs(K, exist_ok=True)
AU, C, DAY, JD0 = 149597870.7, 299792.458, 86400., 2455197.5
GMSUN, GMP = 132712440041.279419, {1: 22031.868551, 2: 324858.592, 399: 398600.435507, 301: 4902.800118, 4: 42828.375816, 5: 126712764.1, 6: 37940584.8418, 7: 5794556.4, 8: 6836527.10058}
G = 6.6743e-20; NAME = {33: "Polyhymnia", 675: "Ludmilla", 152: "Atala", 1686: "De Sitter"}
def get(url, fn, tries=4, **kw):
    if not os.path.exists(K + fn):
        me = kw.pop("method", "GET")
        for i in range(tries):
            try: r = requests.request(me, url, timeout=300, **kw); r.raise_for_status(); open(K + fn, "wb").write(r.content); time.sleep(.3); break
            except requests.RequestException as e: err = e; time.sleep(5 * (i + 1))
        else: raise err
    return K + fn
# ---------- ephemerides: km, TDB days from JD0
from jplephem.spk import SPK
T0, T1 = -5480., 6195.
class Ephem:
    def __init__(s): s.k = SPK.open(get("https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp", "de440s.bsp")); s.tab = {}
    def major(s, t):
        g = lambda a, b: s.k[a, b].compute(JD0, t)[:3]; e = g(0, 3); return g(0, 10), [g(0, 1), g(0, 2), e + g(3, 399), e + g(3, 301)] + [g(0, i) for i in (4, 5, 6, 7, 8)]
    def earth(s, t): a, b = s.k[0, 3].compute_and_differentiate(JD0, t), s.k[3, 399].compute_and_differentiate(JD0, t); return a[0] + b[0], (a[1] + b[1]) / DAY
    def sun(s, t): return s.k[0, 10].compute(JD0, t)
    def small(s, n):
        """barycentric Horizons orbit every 4 days: Hermite table (time, position, velocity)"""
        if n not in s.tab:
            f = get("https://ssd.jpl.nasa.gov/api/horizons.api", f"hz_{n}.txt", params=dict(format="text", COMMAND=f"'{n};'", OBJ_DATA="NO", EPHEM_TYPE="VECTORS", CENTER="'500@0'", START_TIME=f"'JD {JD0 + T0}'", STOP_TIME=f"'JD {JD0 + T1 + 5}'", STEP_SIZE="4d", VEC_TABLE="2", REF_PLANE="FRAME", OUT_UNITS="KM-S", CSV_FORMAT="YES"))
            x = open(f).read(); x = x[x.index("$$SOE") + 5:x.index("$$EOE")]; a = np.array([[float(v) for i, v in enumerate(l.split(",")[:8]) if i != 1] for l in x.strip().split("\n")]); s.tab[n] = a
        return s.tab[n]
def hermite(tab, t):
    i = min(max(int((t - tab[0][0]) / 4), 0), tab[1].shape[1] - 2); u = (t - tab[0][i]) / 4; h = 4 * DAY; p, v = tab[1], tab[2]
    return (1 + 2 * u) * (1 - u)**2 * p[:, i] + u * (1 - u)**2 * h * v[:, i] + u * u * (3 - 2 * u) * p[:, i + 1] + u * u * (u - 1) * h * v[:, i + 1]
# ---------- motion
def rhs_factory(E, tab, gm, ib):
    """state: nominal orbit, 6 state partials and the mass partial (relative to 1e18 kg)"""
    dgm = G * 1e18
    def f(t, y):
        Y = y.reshape(8, 6); x, v = Y[0, :3], Y[0, 3:]; sun, pl = E.major(t); vs = E.k[0, 10].compute_and_differentiate(JD0, t)[1] / DAY; d = x - sun; w = v - vs; r = np.sqrt(d @ d); k = GMSUN / r**3
        a = -k * d + k / C**2 * ((4 * GMSUN / r - w @ w) * d + 4 * (d @ w) * w); J = k * (3 * np.outer(d, d) / r**2 - np.eye(3))
        P = np.array(pl); q = P - x; q2 = (q * q).sum(1); kk = np.array(list(GMP.values())) / q2**1.5; a += kk @ q; J += 3 * (q.T * (kk / q2)) @ q - kk.sum() * np.eye(3)
        q = hermite(tab, t) - x; q2 = (q * q).sum(1); kk = gm / q2**1.5; a += kk @ q; J += 3 * (q.T * (kk / q2)) @ q - kk.sum() * np.eye(3)
        o = np.empty((8, 6)); o[0, :3] = v; o[0, 3:] = a; o[1:, :3] = Y[1:, 3:]; o[1:, 3:] = Y[1:, :3] @ J.T; o[7, 3:] += dgm / q2[ib]**1.5 * q[ib]; return o.ravel() * DAY
    return f
class Path:
    def __init__(s, f, te, x0):
        y0 = np.zeros((8, 6)); y0[0] = x0; y0[1:7] = np.eye(6); y0 = y0.ravel(); sc = np.r_[np.full(3, 1e-3), np.full(3, 1e-10), np.tile(np.r_[np.full(3, 1e-7), np.full(3, 1e-14)], 3), np.tile(np.r_[np.full(3, 1.), np.full(3, 1e-7)], 3), np.full(3, 1e-2), np.full(3, 1e-9)]
        s.te = te; s.a, s.b = [solve_ivp(f, (te, e), y0, method="DOP853", rtol=1e-11, atol=sc, dense_output=True, max_step=8.).sol for e in (T0 + 40, T1 - 5)]
    def __call__(s, t): t = np.atleast_1d(t); o = np.empty((48, len(t))); m = t < s.te; o[:, m] = s.a(t[m]) if m.any() else 0; o[:, ~m] = s.b(t[~m]) if (~m).any() else 0; return o.reshape(8, 6, -1)
def direction(path, t, xo, E, lens):
    """unit vector from the observer (light time, and solar deflection relative to the stars for Gaia), distance, partials of the position"""
    tau = np.full(len(t), 1000. / DAY)
    for _ in range(3): Y = path(t - tau); d = Y[0, :3] - xo; D = np.sqrt((d * d).sum(0)); tau = D / C / DAY
    u = d / D
    if lens:
        s = E.sun(t); e = xo - s; ro = np.sqrt((e * e).sum(0)); e = e / ro; q = Y[0, :3] - s; q = q / np.sqrt((q * q).sum(0)); g = 2 * GMSUN / C**2 / ro / (1 + (q * e).sum(0)); u = u + g * ((u * q).sum(0) * e - (e * u).sum(0) * q); u /= np.sqrt((u * u).sum(0))
    return u, D, Y
# ---------- observations
def gaia(n):
    tap = lambda q, f: pd.read_csv(get("https://gea.esac.esa.int/tap-server/tap/sync", f, method="POST", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)))
    sid = tap(f"select source_id from gaiadr4.sso_source where number_mp={n}", f"src_{n}.csv").source_id.iloc[0]
    d = tap(f"select transit_id,epoch,ra,dec,ra_error_systematic as es,dec_error_systematic as ed,ra_dec_correlation_systematic as cs,ra_error_random as er,dec_error_random as dr,ra_dec_correlation_random as cr,position_angle_scan as pa,x_gaia_geocentric as gx,y_gaia_geocentric as gy,z_gaia_geocentric as gz from gaiadr4.sso_observation where source_id={sid} order by epoch", f"gaia_{n}.csv")
    return d[np.isfinite(d.epoch)]
OBSC = {}
def ground(n):
    if not OBSC:
        for l in open(get("https://www.minorplanetcenter.net/iau/lists/ObsCodes.html", "ObsCodes.html"), errors="replace"):
            try: OBSC[l[:3]] = (np.radians(float(l[4:13])), float(l[13:21]), float(l[21:30]))
            except ValueError: pass
    f = K + f"mpc_{n}.json"
    if not os.path.exists(f): r = requests.request("GET", "https://data.minorplanetcenter.net/api/get-obs", json=dict(desigs=[str(n)], output_format=["OBS_DF"]), timeout=300); r.raise_for_status(); open(f, "w").write(r.text); time.sleep(.5)
    o = []
    for r in json.load(open(f))[0]["OBS_DF"]:
        for l in str(r["obs80"]).split("\n"):   # MPC 80-column format; CCD positions from the ground only
            if len(l) < 80 or l[14] in "SsRrVvXx" or int(l[15:19]) < 1995 or not OBSC.get(l[77:80], (0, 0))[1]: continue
            try: day = float(l[23:32]); o.append((erfa.cal2jd(int(l[15:19]), int(l[20:22]), int(day))[1] + day % 1, 15 * (float(l[32:34]) + float(l[35:37]) / 60 + float(l[38:44]) / 3600), (float(l[45:47]) + float(l[48:50]) / 60 + float(l[51:56]) / 3600) * (-1 if l[44] == "-" else 1), l[77:80]))
            except ValueError: pass
    d = pd.DataFrame(o, columns=["mjd", "ra", "dec", "stn"]).drop_duplicates(["mjd", "stn"]); return d[(d.mjd > 55197 + T0 + 60) & (d.mjd < 55197 + T1 - 10)].sort_values("mjd")
S1 = {"F51": .05, "F52": .05, "W84": .06, "T05": .13, "T08": .13, "M22": .13, "W68": .13, "I41": .12, "G96": .2, "V06": .2, "703": .35, "704": .6, "645": .1, "568": .1, "309": .1, "691": .25, "644": .3, "699": .5, "608": .4}
def fit(n, body, others, E, P):
    big = [1, 2, 3, 4, 7, 10, 15, 16, 31, 48, 52, 65, 87, 88, 107, 451, 511, 532, 704]; ps = [p for p in dict.fromkeys([body] + big + others) if p != n]; A = [E.small(p) for p in ps]; L = min(len(a) for a in A)
    tab = (A[0][:L, 0] - JD0, np.array([a[:L, 1:4] for a in A]), np.array([a[:L, 4:7] for a in A])); gm = np.array([P[p] for p in ps]); f = rhs_factory(E, tab, gm, 0); m0 = P[body] / G / 1e18
    g = gaia(n); tcb = g.epoch.to_numpy(); tg = tcb - 1.550519768e-8 * (JD0 - 2443144.5003725 + tcb) - 6.55e-5 / DAY; ear, _ = E.earth(tg); xg = ear + g[["gx", "gy", "gz"]].to_numpy().T * AU
    ra, de, pa = (np.radians(g[c].to_numpy()) for c in ("ra", "dec", "pa")); s, c = np.sin(pa), np.cos(pa); al = np.array([-np.sin(ra) * s - np.sin(de) * np.cos(ra) * c, np.cos(ra) * s - np.sin(de) * np.sin(ra) * c, np.cos(de) * c]); ug = np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
    def cond(a, b, r): k = 1 / (1 - r * r); return k * ((s / a)**2 + (c / b)**2 - 2 * r * s * c / a / b)
    wr = cond(g.er, g.dr, g.cr).to_numpy(); ws = cond(g.es, g.ed, g.cs).to_numpy(); tr = pd.factorize(g.transit_id)[0]; nt = tr.max() + 1; W = np.bincount(tr, wr); mean = lambda z: np.bincount(tr, wr * z) / W; sg = np.sqrt(1 / W + np.bincount(tr, 1 / ws) / np.bincount(tr))
    o = ground(n); mjd = o.mjd.to_numpy(); ut = np.array([2400000.5 + np.floor(mjd), mjd % 1]); tai = erfa.utctai(*ut); tt = erfa.taitt(*tai); t = tt[0] - JD0 + tt[1]; ls = np.array([OBSC[k] for k in o.stn]).T; th = erfa.gst06a(*ut, *tt) + ls[0]; pn = erfa.pnm06a(*tt); ear, _ = E.earth(t); xo = ear + np.einsum("nji,jn->in", pn, np.array([ls[1] * np.cos(th), ls[1] * np.sin(th), ls[2]]) * 6378.137)
    r_, d_ = np.radians(o.ra.to_numpy()), np.radians(o.dec.to_numpy()); ea = np.array([-np.sin(r_), np.cos(r_), 0 * r_]); ed = np.array([-np.sin(d_) * np.cos(r_), -np.sin(d_) * np.sin(r_), np.cos(d_)]); uo = np.array([np.cos(d_) * np.cos(r_), np.cos(d_) * np.sin(r_), np.sin(d_)])
    s1 = np.array([S1.get(k, .4) for k in o.stn]); night = pd.factorize(o.stn + "_" + (np.floor(mjd - .2)).astype(int).astype(str))[0]; nn = np.bincount(night)[night]; seas = pd.factorize(o.stn + "_" + (np.floor(mjd / 180)).astype(int).astype(str))[0]
    sb = np.where(np.isin(o.stn, ["F51", "F52", "W84"]), .025, np.where(np.isin(o.stn, ["T05", "T08", "M22", "W68", "I41"]), .08, .15)); so = s1 * np.sqrt(nn)   # one night counts as one measurement; a free offset per station and half year with this prior
    te = float(np.round(tg.mean())); hz = E.small(n); i = np.argmin(abs(hz[:, 0] - JD0 - te)); te = hz[i, 0] - JD0; x0 = hz[i, 1:7].copy(); keep = np.ones(len(o), bool); kg = np.ones(nt, bool); AS = 206264.806
    for it in range(4):
        path = Path(f, te, x0); u, D, Y = direction(path, tg, xg, E, True); Rg = mean(((ug - u) * al).sum(0)) * AS * 1e3; Pg = np.array([mean((al * Y[1 + j, :3]).sum(0) / D) for j in range(7)]).T * AS * 1e3
        q = E.sun(tg) - Y[0, :3]; q = q / np.sqrt((q * q).sum(0)); q = q - u * (q * u).sum(0); ph = mean((q * al).sum(0) / D) * AS * 1e3
        u, D, Y = direction(path, t, xo, E, False); Ra, Rd = ((uo - u) * ea).sum(0) * AS, ((uo - u) * ed).sum(0) * AS; Pa, Pd = (np.array([(e * Y[1 + j, :3]).sum(0) / D for j in range(7)]).T * AS for e in (ea, ed))
        if it == 0: k0 = np.hypot(Ra - np.median(Ra), Rd - np.median(Rd)) < 5; keep = k0
        ns = seas.max() + 1; rows = []; fg = 1.
        for sub in range(4):
            N = np.zeros((8 + 2 * ns,) * 2); b = np.zeros(8 + 2 * ns); X = np.c_[Pg, ph] / (sg * fg)[:, None]; N[:8, :8] += X[kg].T @ X[kg]; b[:8] += X[kg].T @ (Rg / sg / fg)[kg]
            for k, (R_, P_) in enumerate(((Ra, Pa), (Rd, Pd))):
                X = np.zeros((len(o), 8 + 2 * ns)); X[:, :7] = P_; X[np.arange(len(o)), 8 + k * ns + seas] = 1; X = (X / so[:, None])[keep]; N += X.T @ X; b += X.T @ (R_ / so)[keep]
            N[7, 7] += 1 / (.4 * 20.)**2; j = np.arange(8, 8 + 2 * ns); p2 = np.r_[np.full(ns, 0.), np.full(ns, 0.)]; np.maximum.at(p2, seas, sb); np.maximum.at(p2, seas + ns, sb); N[j, j] += 1 / np.maximum(p2, .02)**2
            dd = 1 / np.sqrt(np.diag(N)); cov = np.linalg.pinv(N * np.outer(dd, dd), rcond=1e-15, hermitian=True) * np.outer(dd, dd); z = cov @ b; z += cov @ (b - N @ z)
            wa = Ra - Pa @ z[:7] - z[8 + seas]; wd = Rd - Pd @ z[:7] - z[8 + ns + seas]; zz = np.maximum(abs(wa), abs(wd)) / np.sqrt(s1**2 + .05**2); keep = zz < 4; zg = (Rg - Pg @ z[:7] - ph * z[7]) / sg; fg = max(1., 1.48 * np.median(abs(zg))); kg = abs(zg) < 6 * fg
        x0 = x0 + z[:6]
        if it and np.abs(z[:3]).max() < 1: break
    chi = np.sqrt(np.mean((zg[kg] / fg)**2)); return m0 + z[6], np.sqrt(cov[6, 6]), nt, int(keep.sum()), fg, chi
def raw(only=None):
    E = Ephem(); P = pd.read_csv(H + "perturbers.csv").set_index("num").GM_km3_s2.to_dict(); c = pd.read_csv(H + "check_targets.csv", dtype={"others": str}); R = []
    for r in c.itertuples():
        if only and r.body not in only: continue
        if '--one' in sys.argv and R: break
        t0 = time.time()
        try: m, e, a, b, f, x = fit(int(r.target), int(r.body), [int(v) for v in str(r.others).split()], E, P)
        except Exception as ex: print(r.body, r.target, "failed", repr(ex)[:200], flush=True); continue
        R.append((r.body, r.target, m, e, r.mass_table, r.emass_table)); print("  (%d) %-10s from (%d): %7.2f +- %.2f e18 kg | pipeline %7.2f +- %.2f | %d Gaia transits (noise factor %.2f), %d ground positions, %.0f s" % (r.body, NAME[r.body], r.target, m, e, r.mass_table, r.emass_table, a, f, b, time.time() - t0), flush=True)
    d = pd.DataFrame(R, columns=["body", "target", "m", "e", "mt", "et"]); claim = {33: (6.20, .74), 675: (12.0, 2.4), 152: (5.43, 1.24), 1686: (6.76, 3.18)}
    for b, g in d.groupby("body"): w = 1 / g.e**2; m, e = (w * g.m).sum() / w.sum(), w.sum()**-.5; e *= max(1., np.sqrt((w * (g.m - m)**2).sum() / max(1, len(g) - 1))); print("%s from %d raw refits: %.2f +- %.2f e18 kg (published %.2f): published value off by %.1f sigma" % (NAME[b], len(g), m, e, claim[b][0], (claim[b][0] - m) / e))
    d.to_csv(K + "raw_check.csv", index=False)
def table():
    """solve the shipped normal equations (all test asteroids, one row and column per attracting asteroid, unit: change relative to GMref)"""
    z = np.load(H + "mass_equations.npz"); n = z["num"]; N = z["N"] + np.diag(1 / z["prior"]**2); d = 1 / np.sqrt(np.diag(N)); C = np.linalg.inv(N * np.outer(d, d)) * np.outer(d, d); x = C @ z["b"]; m = z["GMref"] * (1 + x) / G / 1e18; e = z["GMref"] * np.sqrt(np.diag(C)) / G / 1e18
    vol = np.pi / 6 * (z["D"] * 1e3)**3; rho = m * 1e15 / vol; er = np.hypot(e * 1e15 / vol, 3 * z["eD"] / z["D"] * rho); c = pd.read_csv(H + "claims.csv").set_index("num"); print("Solved %d masses from %d test asteroids" % (len(n), z["targets"])); hi = 0; ok = 0
    for a in list(c.index) + [16, 22, 87, 21]:
        i = int(np.flatnonzero(n == a)[0]); t = "(%d) %-12s %7.3f +- %.3f e18 kg  density %6.2f +- %.2f g/cm3" % (a, z["name"][i], m[i], e[i], rho[i], er[i])
        if a in c.index: s = (c.m[a] - m[i]) / e[i]; b = (c.m[a] - m[i]) / np.hypot(e[i], c.em[a]); hi += s > 5; ok += rho[i] - 2 * e[i] * 1e15 / vol[i] < 4; t += " | published %.1f g/cm3, %.1f sigma above our mass (our error only), %.1f (both errors)" % (c.rho[a], s, b)
        print(t)
    print("%d of %d published masses are more than 5 of our sigma too high; %d of %d densities are consistent with less than 4 g/cm3 (2 sigma)" % (hi, len(c), ok, len(c)))
    t = pd.read_csv(H + "test_asteroids.csv"); t = t[t.body == 33]; w = 1 / t.error**2; M = (w * t.mass_e18kg).sum() / w.sum(); l = (M * w.sum() - w * t.mass_e18kg) / (w.sum() - w); r = 1e15 / (np.pi / 6 * (z["D"][n == 33][0] * 1e3)**3); print("Polyhymnia from %d test asteroids: %.3f +- %.3f e18 kg; leaving any one out, density %.1f to %.1f g/cm3; heaviest weight %.0f percent (%d)" % (len(t), M, w.sum()**-.5, l.min() * r, l.max() * r, 100 * (w / w.sum()).max(), t.test_asteroid[w.idxmax()]))
if __name__ == "__main__":
    table()
    only = [int(sys.argv[sys.argv.index("--body") + 1])] if "--body" in sys.argv else None
    if "--table" not in sys.argv: raw(only)
