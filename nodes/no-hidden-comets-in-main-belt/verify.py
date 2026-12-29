"""Independent check of the census of hidden forces on asteroids.
Part 1: from the shipped table (census.csv.gz, one row per asteroid) it recomputes the ranking, the largest values against the sign-flip null, and the limits on hidden comets.
Part 2 (raw data, own integrator): for seven bodies with known non-gravitational forces and for main-belt asteroids drawn at random it downloads the Gaia DR4 epochs (ESA archive), all ground CCD
astrometry (Minor Planet Center) and orbits (JPL), integrates 1995 to 2026 and fits the sideways force A2 (1e-13 au/d2 at 1 au, falling with 1/r2), then repeats this with a force of 10 sigma added to the raw positions.
Shares no code with the pipeline. Needs numpy, scipy, pandas, requests, jplephem, numba, astropy, astropy-healpix, pyerfa. Run: python verify.py [--table]"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "2")
import sys, json, time, re, numpy as np, pandas as pd, requests, erfa
from scipy.integrate import solve_ivp
H = os.path.dirname(os.path.abspath(__file__)) + "/"; K = H + "cache/"; os.makedirs(K, exist_ok=True)
AU, C, DAY, JD0 = 149597870.7, 299792.458, 86400., 2455197.5
GMSUN = 132712440041.279419
G = 6.6743e-20
def get(url, fn, tries=15, **kw):
    if not os.path.exists(K + fn):
        me = kw.pop("method", "GET")
        for i in range(tries):
            try: r = requests.request(me, url, timeout=300, **kw); r.raise_for_status(); open(K + fn, "wb").write(r.content); time.sleep(.3); break
            except requests.RequestException as e: err = e; time.sleep(min(60, 5 * (i + 1)))      # the Gaia archive often answers 503 for some minutes
        else: raise err
    return K + fn
# ---------- ephemerides: km, TDB days from JD0. Everything is tabulated once and interpolated (cubic Hermite)
from jplephem.spk import SPK
import numba as nb
T0, T1, HP, HA = -5480., 6195., .5, 4.
SMALL = "https://ssd.jpl.nasa.gov/ftp/eph/small_bodies/asteroids_de441/sb441-n373s.bsp"
class Ephem:
    def __init__(s):
        s.k = SPK.open(get("https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp", "de440s.bsp")); t = np.arange(T0, T1 + 1, HP); g = lambda a, b: np.array([v / u for v, u in zip(s.k[a, b].compute_and_differentiate(JD0, t), (1, DAY))]); e = g(0, 3)
        s.maj = np.array([g(0, 10), g(0, 1), g(0, 2), e + g(3, 399), e + g(3, 301)] + [g(0, i) for i in (4, 5, 6, 7, 8, 9)]).transpose(3, 0, 1, 2).copy()   # time, body, (position, velocity), axis
        s.ta = np.arange(T0, T1 + 5, HA); s.P = pd.read_csv(H + "perturbers.csv").set_index("num").GM_km3_s2; c = K + "small.npz"
        if not os.path.exists(c):   # 373 perturbing asteroids of JPL SB441 (982 MB, read once)
            a = SPK.open(big(SMALL, "sb441-n373s.bsp")); sun = s.k[0, 10].compute_and_differentiate(JD0, s.ta); n = []; o = []
            for q in sorted({x.target for x in a.segments}):
                if q - 2000000 not in s.P.index: continue
                y = np.full((2, 3, len(s.ta)), np.nan)
                for x in a.segments:
                    if x.target == q:
                        m = (s.ta + JD0 >= x.start_jd) & (s.ta + JD0 <= x.end_jd)
                        if m.any(): p, v = x.compute_and_differentiate(JD0, s.ta[m]); y[0][:, m] = p[:3]; y[1][:, m] = v[:3] / DAY
                n.append(q - 2000000); o.append(y + np.array([sun[0], sun[1] / DAY]))
            np.savez(c, n=n, o=np.array(o))
        z = np.load(c); s.num = z["n"]; s.ast = z["o"]; s.hz = {}
    def earth(s, t): return s.k[0, 3].compute(JD0, t) + s.k[3, 399].compute(JD0, t)
    def sun(s, t): return s.k[0, 10].compute(JD0, t)
    def small(s, n):
        """barycentric Horizons orbit every 4 days"""
        if n not in s.hz:
            f = get("https://ssd.jpl.nasa.gov/api/horizons.api", f"hz_{n}.txt", params=dict(format="text", COMMAND=f"'{n};'", OBJ_DATA="NO", EPHEM_TYPE="VECTORS", CENTER="'500@0'", START_TIME=f"'JD {JD0 + T0}'", STOP_TIME=f"'JD {JD0 + T1 + 5}'", STEP_SIZE="4d", VEC_TABLE="2", REF_PLANE="FRAME", OUT_UNITS="KM-S", CSV_FORMAT="YES"))
            x = open(f).read(); x = x[x.index("$$SOE") + 5:x.index("$$EOE")]; s.hz[n] = np.array([[float(v) for i, v in enumerate(l.split(",")[:8]) if i != 1] for l in x.strip().split("\n")])[:len(s.ta)]
        return s.hz[n]
    def perturbers(s, others, skip):
        """tables of all perturbers"""
        k = [i for i, n in enumerate(s.num) if n != skip]; ex = [n for n in others if n != skip and n not in s.num]; A = np.array([s.small(n)[:, 1:].reshape(-1, 2, 3).transpose(1, 2, 0) for n in ex]).reshape(-1, 2, 3, len(s.ta))
        return np.concatenate([A, s.ast[k]]).transpose(3, 0, 1, 2).copy(), np.r_[s.P[ex], s.P[s.num[k]]].astype(float)
def big(url, fn):
    f = K + fn
    if not os.path.exists(f):
        with requests.get(url, stream=True, timeout=300) as r:
            r.raise_for_status()
            with open(f + ".part", "wb") as o:
                for c in r.iter_content(1 << 22): o.write(c)
        os.rename(f + ".part", f)
    return f
@nb.njit(cache=False)
def herm(tab, t, h, out):
    x = (t - T0) / h; i = min(max(int(x), 0), tab.shape[0] - 2); u = x - i; a = (1 + 2 * u) * (1 - u)**2; b = u * (1 - u)**2 * h * DAY; c = u * u * (3 - 2 * u); d = u * u * (u - 1) * h * DAY
    for p in range(tab.shape[1]):
        for k in range(3): out[p, k] = a * tab[i, p, 0, k] + b * tab[i, p, 1, k] + c * tab[i + 1, p, 0, k] + d * tab[i + 1, p, 1, k]
    return i, u
GMP = np.array([22031.868551, 324858.592, 398600.435507, 4902.800118, 42828.375816, 126712764.1, 37940584.8418, 5794556.4, 6836527.10058, 975.5])
@nb.njit(cache=False)
def rhs(t, y, maj, ast, gm, A2):
    """y: orbit (6), six state partials (36), partial of A2 (6). A2 in 1e-13 au/d2"""
    P = np.empty((11, 3)); A = np.empty((ast.shape[1], 3)); i, u = herm(maj, t, HP, P); herm(ast, t, HA, A); x = y[:3]; v = y[3:6]; vs = (1 - u) * maj[i, 0, 1] + u * maj[i + 1, 0, 1]; d = x - P[0]; w = v - vs; r = np.sqrt((d * d).sum()); k = GMSUN / r**3
    a = -k * d + k / C**2 * ((4 * GMSUN / r - (w * w).sum()) * d + 4 * (d * w).sum() * w); J = np.zeros((3, 3)); am = np.zeros(3)
    for p in range(3):
        for q in range(3): J[p, q] = 3 * k * d[p] * d[q] / r**2
        J[p, p] -= k
    for b in range(10 + A.shape[0]):
        if b < 10: e0, e1, e2 = P[b + 1, 0] - x[0], P[b + 1, 1] - x[1], P[b + 1, 2] - x[2]; g = GMP[b]
        else: e0, e1, e2 = A[b - 10, 0] - x[0], A[b - 10, 1] - x[1], A[b - 10, 2] - x[2]; g = gm[b - 10]
        r2 = e0 * e0 + e1 * e1 + e2 * e2; f = 1 / (r2 * np.sqrt(r2)); a[0] += g * f * e0; a[1] += g * f * e1; a[2] += g * f * e2
        if b < 10:
            e = (e0, e1, e2)
            for p in range(3):
                for q in range(3): J[p, q] += 3 * g * f / r2 * e[p] * e[q]
                J[p, p] -= g * f
    hx, hy, hz = d[1] * w[2] - d[2] * w[1], d[2] * w[0] - d[0] * w[2], d[0] * w[1] - d[1] * w[0]; hn = np.sqrt(hx * hx + hy * hy + hz * hz); q = 1e-13 * AU / DAY**2 * (AU / r)**2 / hn / r; am[0] = q * (hy * d[2] - hz * d[1]); am[1] = q * (hz * d[0] - hx * d[2]); am[2] = q * (hx * d[1] - hy * d[0]); a += A2 * am
    o = np.empty(48); o[:3] = v; o[3:6] = a
    for m in range(1, 8):
        for p in range(3): o[6 * m + p] = y[6 * m + 3 + p]; o[6 * m + 3 + p] = J[p, 0] * y[6 * m] + J[p, 1] * y[6 * m + 1] + J[p, 2] * y[6 * m + 2] + (am[p] if m == 7 else 0.)
    return o * DAY
class Path:
    def __init__(s, E, tab, te, x0, extra=0.):
        y0 = np.zeros((8, 6)); y0[0] = x0; y0[1:7] = np.eye(6); y0 = y0.ravel(); sc = np.r_[np.full(3, 1e-3), np.full(3, 1e-10), np.tile(np.r_[np.full(3, 1e-7), np.full(3, 1e-14)], 3), np.tile(np.r_[np.full(3, 1.), np.full(3, 1e-7)], 3), np.full(3, 1e-2), np.full(3, 1e-9)]
        s.te = te; s.a, s.b = [solve_ivp(rhs, (te, e), y0, method="DOP853", rtol=1e-11, atol=sc, dense_output=True, max_step=10., args=(E.maj, *tab, extra)).sol for e in (T0 + 40, T1 - 5)]
    def __call__(s, t): t = np.atleast_1d(t); o = np.empty((48, len(t))); m = t < s.te; o[:, m] = s.a(t[m]) if m.any() else 0; o[:, ~m] = s.b(t[~m]) if (~m).any() else 0; return o.reshape(8, 6, -1)
def direction(path, t, xo, E, lens):
    """unit vector from the observer (light time, and solar deflection relative to the stars for Gaia), distance, orbit and partials"""
    tau = np.full(len(t), 1000. / DAY)
    for _ in range(3): Y = path(t - tau); d = Y[0, :3] - xo; D = np.sqrt((d * d).sum(0)); tau = D / C / DAY
    u = d / D
    if lens:
        s = E.sun(t); e = xo - s; ro = np.sqrt((e * e).sum(0)); e = e / ro; q = Y[0, :3] - s; q = q / np.sqrt((q * q).sum(0)); g = 2 * GMSUN / C**2 / ro / (1 + (q * e).sum(0)); u = u + g * ((u * q).sum(0) * e - (e * u).sum(0) * q); u /= np.sqrt((u * u).sum(0))
    return u, D, Y
# ---------- observations
GD = {}
def gaia(n):
    """Gaia DR4 epochs of one asteroid; the first call reads all test asteroids in one query"""
    if not GD:
        l = ",".join(map(str, sorted(set(pd.read_csv(H + "check_targets.csv").target)))); tap = lambda q, f: pd.read_csv(get("https://gea.esac.esa.int/tap-server/tap/sync", f, method="POST", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC="200000", QUERY=q)))
        i = tap(f"select source_id,number_mp from gaiadr4.sso_source where number_mp in ({l})", "gaia_ids.csv").set_index("source_id").number_mp; ids = ",".join(map(str, i.index))
        d = tap(f"select source_id,transit_id,epoch,ra,dec,ra_error_systematic as es,dec_error_systematic as ed,ra_dec_correlation_systematic as cs,ra_error_random as er,dec_error_random as dr,ra_dec_correlation_random as cr,position_angle_scan as pa,x_gaia_geocentric as gx,y_gaia_geocentric as gy,z_gaia_geocentric as gz from gaiadr4.sso_observation where source_id in ({ids})", "gaia_epochs.csv")
        d = d[np.isfinite(d.epoch)].sort_values("epoch", kind="stable"); GD.update({int(i[k]): g.reset_index(drop=True) for k, g in d.groupby("source_id")}); print("Gaia: %d positions of %d asteroids" % (len(d), len(GD)), flush=True)
    return GD[n]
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
            try: day = float(l[23:32]); o.append((erfa.cal2jd(int(l[15:19]), int(l[20:22]), int(day))[1] + day % 1, 15 * (float(l[32:34]) + float(l[35:37]) / 60 + float(l[38:44]) / 3600), (float(l[45:47]) + float(l[48:50]) / 60 + float(l[51:56]) / 3600) * (-1 if l[44] == "-" else 1), l[77:80], l[71]))
            except ValueError: pass
    d = pd.DataFrame(o, columns=["mjd", "ra", "dec", "stn", "cat"]).drop_duplicates(["mjd", "stn"]); return d[(d.mjd > 55197 + T0 + 60) & (d.mjd < 55197 + T1 - 10)].sort_values("mjd")
BIAS = {}
def debias(o):
    """star catalogue errors (Eggl et al. 2020), arcsec, 12288 x 4 = 49152 HEALPix cells"""
    from astropy_healpix import healpy as hp
    if not BIAS:
        import tarfile; t = tarfile.open(get("https://ssd.jpl.nasa.gov/ftp/ssd/debias/debias_2018.tgz", "debias_2018.tgz")).extractfile("bias.dat").read().decode().split("\n"); BIAS["t"] = np.array([l.split() for l in t if l[:1] != "!" and len(l.split()) == 104], float); BIAS["c"] = {c: i for i, c in enumerate("abcdegijlmnopqrtuvwLNQRSUY")}
    p = hp.ang2pix(64, np.pi / 2 - np.radians(o.dec.to_numpy()), np.radians(o.ra.to_numpy())); i = np.array([BIAS["c"].get(c, -1) for c in o.cat]); y = (o.mjd.to_numpy() - 51544.5) / 365.25; f = lambda k: np.where(i >= 0, BIAS["t"][p, 4 * i + k] + y * BIAS["t"][p, 4 * i + k + 2] / 1000, 0.); return f(0), f(1)
S1 = {"F51": .05, "F52": .05, "W84": .06, "T05": .13, "T08": .13, "M22": .13, "W68": .13, "I41": .12, "G96": .2, "V06": .2, "703": .35, "704": .6, "645": .1, "568": .1, "309": .1, "691": .25, "644": .3, "699": .5, "608": .4}
def fit(n, others, E, inject=0., drop=np.nan):
    """A2 of one asteroid. inject: extra A2 whose full effect is first added to the measured positions"""
    tab = E.perturbers(others, n); AS = 206264.806
    g = gaia(n); tcb = g.epoch.to_numpy(); tg = tcb - 1.550519768e-8 * (JD0 - 2443144.5003725 + tcb) - 6.55e-5 / DAY; xg = E.earth(tg) + g[["gx", "gy", "gz"]].to_numpy().T * AU
    ra, de, pa = (np.radians(g[c].to_numpy()) for c in ("ra", "dec", "pa")); s, c = np.sin(pa), np.cos(pa); al = np.array([-np.sin(ra) * s - np.sin(de) * np.cos(ra) * c, np.cos(ra) * s - np.sin(de) * np.sin(ra) * c, np.cos(de) * c]); ug = np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
    def cond(a, b, r): k = 1 / (1 - r * r); return k * ((s / a)**2 + (c / b)**2 - 2 * r * s * c / a / b)
    wr = cond(g.er, g.dr, g.cr).to_numpy(); ws = cond(g.es, g.ed, g.cs).to_numpy(); tr = pd.factorize(g.transit_id)[0]; nt = tr.max() + 1; W = np.bincount(tr, wr); mean = lambda z: np.bincount(tr, wr * z) / W; sg = np.sqrt(1 / W + np.bincount(tr, 1 / ws) / np.bincount(tr))
    o = ground(n); mjd = o.mjd.to_numpy(); ut = np.array([2400000.5 + np.floor(mjd), mjd % 1]); tt = erfa.taitt(*erfa.utctai(*ut)); t = tt[0] - JD0 + tt[1]; ls = np.array([OBSC[k] for k in o.stn]).T; th = erfa.gst06a(*ut, *tt) + ls[0]; pn = erfa.pnm06a(*tt); xo = E.earth(t) + np.einsum("nji,jn->in", pn, np.array([ls[1] * np.cos(th), ls[1] * np.sin(th), ls[2]]) * 6378.137)
    r_, d_ = np.radians(o.ra.to_numpy()), np.radians(o.dec.to_numpy()); ea = np.array([-np.sin(r_), np.cos(r_), 0 * r_]); ed = np.array([-np.sin(d_) * np.cos(r_), -np.sin(d_) * np.sin(r_), np.cos(d_)]); uo = np.array([np.cos(d_) * np.cos(r_), np.cos(d_) * np.sin(r_), np.sin(d_)]); ba, bd = debias(o)
    s1 = np.array([S1.get(k, .4) for k in o.stn]); night = pd.factorize(o.stn + "_" + (np.floor(mjd - .2)).astype(int).astype(str))[0]; nn = np.bincount(night)[night]; seas = pd.factorize(o.stn + "_" + (np.floor(mjd / 180)).astype(int).astype(str))[0]; ns = seas.max() + 1
    sb = np.where(np.isin(o.stn, ["F51", "F52", "W84"]), .025, np.where(np.isin(o.stn, ["T05", "T08", "M22", "W68", "I41"]), .08, .15)); so = s1 * np.sqrt(nn); p2 = np.zeros(2 * ns); np.maximum.at(p2, seas, sb); np.maximum.at(p2, seas + ns, sb)   # one night counts as one measurement; a free offset per station and half year with this prior
    hz = E.small(n); te = hz[np.argmin(abs(E.ta - tg.mean())), 0] - JD0; x0 = hz[np.argmin(abs(hz[:, 0] - JD0 - te)), 1:7].copy(); keep = np.ones(len(o), bool); kd = ~(abs(mean(tcb) - drop) < .2); kg = kd.copy(); ig = 0.; ia = 0.; id_ = 0.
    def predict(path): u, D, Y = direction(path, tg, xg, E, True); v, B, Z = direction(path, t, xo, E, False); return u, D, Y, v, B, Z
    for it in range(4):
        u, D, Y, v, B, Z = predict(Path(E, tab, te, x0))
        if it == 0 and inject: q = predict(Path(E, tab, te, x0, inject)); ig = mean(((q[0] - u) * al).sum(0)) * AS * 1e3; ia = ((q[3] - v) * ea).sum(0) * AS; id_ = ((q[3] - v) * ed).sum(0) * AS
        Rg = mean(((ug - u) * al).sum(0)) * AS * 1e3 + ig; Pg = np.array([mean((al * Y[1 + j, :3]).sum(0) / D) for j in range(7)]).T * AS * 1e3; q = E.sun(tg) - Y[0, :3]; q = q / np.sqrt((q * q).sum(0)); q = q - u * (q * u).sum(0); ph = mean((q * al).sum(0) / D) * AS * 1e3
        Ra, Rd = ((uo - v) * ea).sum(0) * AS - ba + ia, ((uo - v) * ed).sum(0) * AS - bd + id_; Pa, Pd = (np.array([(e * Z[1 + j, :3]).sum(0) / B for j in range(7)]).T * AS for e in (ea, ed))
        if it == 0: keep = np.hypot(Ra - np.median(Ra), Rd - np.median(Rd)) < 5 + 10 * (inject > 0)
        fg = 1.
        for sub in range(5):
            N = np.zeros((8 + 2 * ns,) * 2); b = np.zeros(8 + 2 * ns); X = np.c_[Pg, ph] / (sg * fg)[:, None]; N[:8, :8] += X[kg].T @ X[kg]; b[:8] += X[kg].T @ (Rg / sg / fg)[kg]
            for k, (R_, P_) in enumerate(((Ra, Pa), (Rd, Pd))):
                w = keep / so**2; j = 8 + k * ns + np.arange(ns); N[:7, :7] += (P_ * w[:, None]).T @ P_; b[:7] += P_.T @ (w * R_); N[j, j] += np.bincount(seas, w, ns); b[j] += np.bincount(seas, w * R_, ns); z = np.array([np.bincount(seas, w * P_[:, m], ns) for m in range(7)]); N[:7, j] += z; N[j, :7] += z.T
            N[7, 7] += 1 / (.4 * 20.)**2; j = np.arange(8, 8 + 2 * ns); N[j, j] += 1 / p2**2
            dd = 1 / np.sqrt(np.diag(N)); cov = np.linalg.pinv(N * np.outer(dd, dd), rcond=1e-15, hermitian=True) * np.outer(dd, dd); z = cov @ b; z += cov @ (b - N @ z)
            wa = Ra - Pa @ z[:7] - z[8 + seas]; wd = Rd - Pd @ z[:7] - z[8 + ns + seas]; zz = np.maximum(abs(wa), abs(wd)) / np.sqrt(s1**2 + .05**2); keep = zz < 4 * max(1., np.median(zz)); zg = (Rg - Pg @ z[:7] - ph * z[7]) / sg; fg = max(1., 1.48 * np.median(abs(zg))); kg = (abs(zg) < 6 * fg) & kd
        x0 = x0 + z[:6]
        if it and np.abs(z[:3]).max() < 1: break
    return z[6], np.sqrt(cov[6, 6]), nt, int(keep.sum()), fg
def raw():
    E = Ephem(); print("ephemerides ready, %.0f s" % (time.time() - TT), flush=True); c = pd.read_csv(H + "check_targets.csv", dtype={"others": str}).fillna({"others": ""}); R = []; X = []
    for r in c.itertuples():
        t0 = time.time(); a = (int(r.target), [int(v) for v in r.others.split()], E); m, e, ng, nk, f = fit(*a); x = 10 * e; i = (fit(*a, inject=x)[0] - m) / x
        R.append((r.target, r.kind, m, e, r.A2, r.eA2, r.JPL, r.eJPL, i)); print("  (%d) %-9s A2 %7.3f +- %.3f | pipeline %7.3f +- %.3f | JPL %s | %d Gaia transits (noise factor %.2f), %d ground positions | 10 sigma injected: %.0f%% recovered, %.0f s" % (r.target, r.kind, m, e, r.A2, r.eA2, "none" if np.isnan(r.JPL) else "%.3f" % r.JPL, ng, f, nk, 100 * i, time.time() - t0), flush=True)
        if r.kind == "rejected": m2, e2, *_ = fit(*a, drop=r.drop_day); print("      without the Gaia transit of %.2f: A2 %.3f +- %.3f" % (2010 + r.drop_day / 365.25, m2, e2), flush=True); R[-1] = R[-1][:8] + (i,); X.append((r.target, m, e, m2, e2))
    pd.DataFrame(X, columns=["target", "m", "e", "m_without", "e_without"]).to_csv(K + "rejected.csv", index=False)
    d = pd.DataFrame(R, columns=["target", "kind", "m", "e", "A2", "eA2", "JPL", "eJPL", "inj"]); d.to_csv(K + "raw_check.csv", index=False); k = d[d.kind == "known"]; q = d[d.kind == "random"]
    print("known forces: rms difference from JPL %.2f sigma; %d random main-belt asteroids: rms A2 %.2f sigma, largest %.2f; injected force recovered on average %.0f%%" % (np.sqrt(((k.m - k.JPL)**2 / (k.e**2 + k.eJPL**2)).mean()), len(q), np.sqrt(((q.m / q.e)**2).mean()), (q.m / q.e).abs().max(), 100 * d.inj.median()))
def table():
    d = pd.read_csv(H + "census.csv.gz") if os.path.exists(H + "census.csv.gz") else pd.concat([pd.read_csv(H + "census_%d.csv.gz" % k) for k in (1, 2)], ignore_index=True); g = d[(d.good == 1)]; m = g[g.main_belt == 1]; mad = lambda x: 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x))); print("%d asteroids pass the quality cuts, %d of them in the main belt" % (len(g), len(m)))
    s = max(1., mad(m.A2 / m.eA2) / mad(m.null_A2)); z = (g.A2 / g.eA2 / s).abs(); o = z.sort_values(ascending=False).index[:5]; print("largest sideways forces of all: " + ", ".join("(%d) %.1f sigma" % (g.num[i], z[i]) for i in o)); print("main belt: largest |A2| %.2f sigma, largest in the flipped data %.2f sigma (error scale %.2f)" % (z[m.index].max(), m.null_A2.abs().max(), s)); print("main belt above 6.5 sigma: " + (", ".join("(%d) %.1f" % (m.num[i], z[i]) for i in m.index[z[m.index] > 6.5]) or "none") + " (each is tested by leaving out single Gaia transits, see check_targets.csv)")
    c = pd.read_csv(H + "completeness.csv"); SEEN = lambda z: np.interp(np.asarray(z, float), np.r_[0, 3.5, c.z.values[:-1], 100], np.r_[0, 0, np.maximum.accumulate(c.both.values[:-1]), 1.])      # share of planted forces found by the whole search, second stage included
    b = pd.read_csv(H + "second_stage.csv"); k = b[b.passes_cuts & (b.sigma.abs() > 6.5)]; print("second stage: %d asteroids that the first stage had cut or could not join; above 6.5 sigma and passing the cuts: %s" % (len(b), ", ".join("(%d) %.1f" % (i.number, i.sigma) for i in k.itertuples())))
    e = m.eA2 * s; f = lambda r: .1112620426 * (r / 2.808)**-2.15 * (1 + (r / 2.808)**5.093)**-4.6142; E_ = (np.arange(256) + .5) * 2 * np.pi / 256; r = m.a.to_numpy()[:, None] * (1 - m.e.to_numpy()[:, None] * np.cos(E_)); w = f(r).mean(1) / (r**-2.).mean(1)
    for nm, A, D0 in (("238P", 1000., .8), ("358P", 2300., .64)):
        for lab, k in (("all main belt", m.a > 0), ("outer belt (a > 2.82 au)", m.a > 2.82)): x = SEEN(A * w * D0 / m.D / e)[k].sum(); print("a push like comet %s (same active fraction of the surface) would be seen in %.0f of %d asteroids, %s: at most 1 in %.0f has one (95%%)" % (nm, x, k.sum(), lab, x / 3))
    rho = np.where(m.a > 2.7, 1700., 2300.); Q = e * 1e-13 * AU * 1e3 / DAY**2 / (m.a**2 * np.sqrt(1 - m.e**2)) * np.pi / 6 * (m.D * 1e3)**3 * rho / 500.; print("sideways gas loss (500 m/s) that gives 6.5 sigma, median asteroid of %.1f km: %.3f kg/s; 1 kg/s would be seen in %.0f asteroids" % (m.D.median(), 6.5 * Q.median(), SEEN(1 / Q).sum())); print("   of these in the outer belt: %.0f; same gas production as 238P: whole belt %.0f, outer belt %.0f" % (SEEN(1 / Q)[m.a > 2.82].sum(), *[SEEN(1000. * w * (.8 / m.D)**3 / e)[q].sum() for q in (m.a > 0, m.a > 2.82)]))

TT = time.time()
if __name__ == "__main__":
    table()
    if "--table" not in sys.argv: raw()
    print("total %.0f s" % (time.time() - TT))
