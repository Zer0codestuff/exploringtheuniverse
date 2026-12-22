"""Independent check of the masses of four 'ultradense' asteroids: Polyhymnia, Ludmilla, Atala, De Sitter.
Part 1 (raw data, own integrator, about 15 minutes with an empty cache, 2 minutes after that; downloads 1.2 GB): for the leading test asteroids it downloads the Gaia DR4 epochs (ESA archive), all ground CCD astrometry
(Minor Planet Center) and the orbits of the perturbers (JPL SB441 and Horizons), integrates each test asteroid from 1995 to 2026 with scipy and solves for the mass of the asteroid it passed.
It repeats the fit after adding the full effect of the published mass to the raw positions, and weighs 7 bodies of known mass in the same way.
Part 2: rebuilds the published masses and densities from the per-asteroid table (mass_equations.npz).
Shares no code with the pipeline that made the result. Needs numpy, scipy, pandas, requests, jplephem, numba, astropy, astropy-healpix, pyerfa. Run: python verify.py [--table] [--body 33]"""
import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "2")
import sys, json, time, re, numpy as np, pandas as pd, requests, erfa
from scipy.integrate import solve_ivp
H = os.path.dirname(os.path.abspath(__file__)) + "/"; K = H + "cache/"; os.makedirs(K, exist_ok=True)
AU, C, DAY, JD0 = 149597870.7, 299792.458, 86400., 2455197.5
GMSUN = 132712440041.279419
G = 6.6743e-20; NAME = {33: "Polyhymnia", 675: "Ludmilla", 152: "Atala", 1686: "De Sitter"}
def get(url, fn, tries=4, **kw):
    if not os.path.exists(K + fn):
        me = kw.pop("method", "GET")
        for i in range(tries):
            try: r = requests.request(me, url, timeout=300, **kw); r.raise_for_status(); open(K + fn, "wb").write(r.content); time.sleep(.3); break
            except requests.RequestException as e: err = e; time.sleep(5 * (i + 1))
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
    def perturbers(s, first, others, skip):
        """tables of all perturbers with the weighed body first"""
        k = [i for i, n in enumerate(s.num) if n not in (first, skip)]; ex = [n for n in dict.fromkeys([first] + others) if n != skip and (n == first or n not in s.num)]; A = np.array([s.small(n)[:, 1:].reshape(-1, 2, 3).transpose(1, 2, 0) for n in ex])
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
def rhs(t, y, maj, ast, gm, extra):
    """y: orbit (6), six state partials (36), partial of the mass of perturber 0 in units of 1e18 kg (6). extra: added GM of perturber 0"""
    P = np.empty((11, 3)); A = np.empty((ast.shape[1], 3)); i, u = herm(maj, t, HP, P); herm(ast, t, HA, A); x = y[:3]; v = y[3:6]; vs = (1 - u) * maj[i, 0, 1] + u * maj[i + 1, 0, 1]; d = x - P[0]; w = v - vs; r = np.sqrt((d * d).sum()); k = GMSUN / r**3
    a = -k * d + k / C**2 * ((4 * GMSUN / r - (w * w).sum()) * d + 4 * (d * w).sum() * w); J = np.zeros((3, 3)); am = np.zeros(3)
    for p in range(3):
        for q in range(3): J[p, q] = 3 * k * d[p] * d[q] / r**2
        J[p, p] -= k
    for b in range(10 + A.shape[0]):
        if b < 10: e0, e1, e2 = P[b + 1, 0] - x[0], P[b + 1, 1] - x[1], P[b + 1, 2] - x[2]; g = GMP[b]
        else: e0, e1, e2 = A[b - 10, 0] - x[0], A[b - 10, 1] - x[1], A[b - 10, 2] - x[2]; g = gm[b - 10] + (extra if b == 10 else 0.)
        r2 = e0 * e0 + e1 * e1 + e2 * e2; f = 1 / (r2 * np.sqrt(r2)); a[0] += g * f * e0; a[1] += g * f * e1; a[2] += g * f * e2
        if b == 10: am[0] = f * e0 * G * 1e18; am[1] = f * e1 * G * 1e18; am[2] = f * e2 * G * 1e18
        if b < 11:
            e = (e0, e1, e2)
            for p in range(3):
                for q in range(3): J[p, q] += 3 * g * f / r2 * e[p] * e[q]
                J[p, p] -= g * f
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
def fit(n, body, others, E, inject=0.):
    """mass of one body (1e18 kg) from one test asteroid. inject: extra mass whose full effect is first added to the measured positions"""
    tab = E.perturbers(body, others, n); m0 = E.P[body] / G / 1e18; AS = 206264.806
    g = gaia(n); tcb = g.epoch.to_numpy(); tg = tcb - 1.550519768e-8 * (JD0 - 2443144.5003725 + tcb) - 6.55e-5 / DAY; xg = E.earth(tg) + g[["gx", "gy", "gz"]].to_numpy().T * AU
    ra, de, pa = (np.radians(g[c].to_numpy()) for c in ("ra", "dec", "pa")); s, c = np.sin(pa), np.cos(pa); al = np.array([-np.sin(ra) * s - np.sin(de) * np.cos(ra) * c, np.cos(ra) * s - np.sin(de) * np.sin(ra) * c, np.cos(de) * c]); ug = np.array([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)])
    def cond(a, b, r): k = 1 / (1 - r * r); return k * ((s / a)**2 + (c / b)**2 - 2 * r * s * c / a / b)
    wr = cond(g.er, g.dr, g.cr).to_numpy(); ws = cond(g.es, g.ed, g.cs).to_numpy(); tr = pd.factorize(g.transit_id)[0]; nt = tr.max() + 1; W = np.bincount(tr, wr); mean = lambda z: np.bincount(tr, wr * z) / W; sg = np.sqrt(1 / W + np.bincount(tr, 1 / ws) / np.bincount(tr))
    o = ground(n); mjd = o.mjd.to_numpy(); ut = np.array([2400000.5 + np.floor(mjd), mjd % 1]); tt = erfa.taitt(*erfa.utctai(*ut)); t = tt[0] - JD0 + tt[1]; ls = np.array([OBSC[k] for k in o.stn]).T; th = erfa.gst06a(*ut, *tt) + ls[0]; pn = erfa.pnm06a(*tt); xo = E.earth(t) + np.einsum("nji,jn->in", pn, np.array([ls[1] * np.cos(th), ls[1] * np.sin(th), ls[2]]) * 6378.137)
    r_, d_ = np.radians(o.ra.to_numpy()), np.radians(o.dec.to_numpy()); ea = np.array([-np.sin(r_), np.cos(r_), 0 * r_]); ed = np.array([-np.sin(d_) * np.cos(r_), -np.sin(d_) * np.sin(r_), np.cos(d_)]); uo = np.array([np.cos(d_) * np.cos(r_), np.cos(d_) * np.sin(r_), np.sin(d_)]); ba, bd = debias(o)
    s1 = np.array([S1.get(k, .4) for k in o.stn]); night = pd.factorize(o.stn + "_" + (np.floor(mjd - .2)).astype(int).astype(str))[0]; nn = np.bincount(night)[night]; seas = pd.factorize(o.stn + "_" + (np.floor(mjd / 180)).astype(int).astype(str))[0]; ns = seas.max() + 1
    sb = np.where(np.isin(o.stn, ["F51", "F52", "W84"]), .025, np.where(np.isin(o.stn, ["T05", "T08", "M22", "W68", "I41"]), .08, .15)); so = s1 * np.sqrt(nn); p2 = np.zeros(2 * ns); np.maximum.at(p2, seas, sb); np.maximum.at(p2, seas + ns, sb)   # one night counts as one measurement; a free offset per station and half year with this prior
    hz = E.small(n); te = hz[np.argmin(abs(E.ta - tg.mean())), 0] - JD0; x0 = hz[np.argmin(abs(hz[:, 0] - JD0 - te)), 1:7].copy(); keep = np.ones(len(o), bool); kg = np.ones(nt, bool); ig = 0.; ia = 0.; id_ = 0.
    def predict(path): u, D, Y = direction(path, tg, xg, E, True); v, B, Z = direction(path, t, xo, E, False); return u, D, Y, v, B, Z
    for it in range(4):
        u, D, Y, v, B, Z = predict(Path(E, tab, te, x0))
        if it == 0 and inject: q = predict(Path(E, tab, te, x0, inject * 1e18 * G)); ig = mean(((q[0] - u) * al).sum(0)) * AS * 1e3; ia = ((q[3] - v) * ea).sum(0) * AS; id_ = ((q[3] - v) * ed).sum(0) * AS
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
            wa = Ra - Pa @ z[:7] - z[8 + seas]; wd = Rd - Pd @ z[:7] - z[8 + ns + seas]; zz = np.maximum(abs(wa), abs(wd)) / np.sqrt(s1**2 + .05**2); keep = zz < 4 * max(1., np.median(zz)); zg = (Rg - Pg @ z[:7] - ph * z[7]) / sg; fg = max(1., 1.48 * np.median(abs(zg))); kg = abs(zg) < 6 * fg
        x0 = x0 + z[:6]
        if it and np.abs(z[:3]).max() < 1: break
    return m0 + z[6], np.sqrt(cov[6, 6]), nt, int(keep.sum()), fg
CLAIM = {33: (6.20, .74), 675: (12.0, 2.4), 152: (5.43, 1.24), 1686: (6.76, 3.18)}
def comb(m, e): w = 1 / e**2; return (w * m).sum() / w.sum(), w.sum()**-.5
def raw(only=None, inj=True):
    E = Ephem(); print("ephemerides ready, %.0f s" % (time.time() - TT), flush=True); c = pd.read_csv(H + "check_targets.csv", dtype={"others": str}).fillna({"others": ""}); R = []
    for r in c.itertuples():
        if only and r.body not in only: continue
        t0 = time.time(); a = (int(r.target), int(r.body), [int(v) for v in r.others.split()], E); m, e, ng, nk, f = fit(*a); i = mi = ei = np.nan
        if inj and r.kind == "claim": x = CLAIM[r.body][0]; v = fit(*a, inject=x); mi, ei = v[:2]; i = (mi - m) / x
        R.append((r.body, r.kind, r.target, m, e, r.mass_table, r.emass_table, r.known, r.eknown, i, mi, ei)); print("  (%d) from (%d): %7.2f +- %.2f e18 kg | pipeline %7.2f +- %.2f | %d Gaia transits (noise factor %.2f), %d ground positions%s, %.0f s" % (r.body, r.target, m, e, r.mass_table, r.emass_table, ng, f, nk, "" if np.isnan(i) else ", claimed mass injected: %.0f%% recovered" % (100 * i), time.time() - t0), flush=True)
    d = pd.DataFrame(R, columns=["body", "kind", "target", "m", "e", "mt", "et", "known", "eknown", "inj", "mi", "ei"]); d.to_csv(K + "raw_check.csv", index=False); k = d[d.kind == "control"]; s = 1.
    if len(k):   # error scale from bodies whose mass is known from spacecraft or satellites
        p = (k.m - k.known) / np.hypot(k.e, k.eknown); s = max(1., np.sqrt((p**2).mean())); print("Controls: %d refits of %d bodies of known mass, rms pull %.2f, mean %.2f. All errors below are multiplied by %.2f" % (len(k), k.body.nunique(), np.sqrt((p**2).mean()), p.mean(), s))
        for b, g in k.groupby("body"): m, e = comb(g.m, g.e); print("  control (%d): %.2f +- %.2f, known %.2f +- %.2f e18 kg" % (b, m, e * s, g.known.iloc[0], g.eknown.iloc[0]))
    for b, g in d[d.kind == "claim"].groupby("body"): m, e = comb(g.m, g.e); e *= max(s, np.sqrt((((g.m - m) / g.e)**2).sum() / max(1, len(g) - 1))); print("%s from %d raw refits: %.2f +- %.2f e18 kg (published %.2f +- %.2f); " % (NAME[b], len(g), m, e, *CLAIM[b]) + ("" if g.mi.isna().any() else "after adding the published mass to the raw data: %.2f, so %.0f percent recovered" % (comb(g.mi, g.ei)[0], 100 * (comb(g.mi, g.ei)[0] - m) / CLAIM[b][0])))
def table():
    """solve the shipped normal equations (all test asteroids, one row and column per attracting asteroid, unit: change relative to GMref)"""
    z = np.load(H + "mass_equations.npz"); n = z["num"]; N = z["N"] + np.diag(1 / z["prior"]**2); d = 1 / np.sqrt(np.diag(N)); C = np.linalg.inv(N * np.outer(d, d)) * np.outer(d, d); x = C @ z["b"]; m = z["GMref"] * (1 + x) / G / 1e18; e = z["GMref"] * np.sqrt(np.diag(C)) / G / 1e18
    vol = np.pi / 6 * (z["D"] * 1e3)**3; rho = m * 1e15 / vol; er = np.hypot(e * 1e15 / vol, 3 * z["eD"] / z["D"] * rho); c = pd.read_csv(H + "claims.csv").set_index("num"); print("Solved %d masses from %d test asteroids" % (len(n), z["targets"])); hi = 0; ok = 0
    for a in list(c.index) + [16, 22, 87, 21]:
        i = int(np.flatnonzero(n == a)[0]); t = "(%d) %-12s %7.3f +- %.3f e18 kg  density %6.2f +- %.2f g/cm3" % (a, z["name"][i], m[i], e[i], rho[i], er[i])
        if a in c.index: s = m[i] + 2 * e[i]; hi += c.m[a] > m[i] + 5 * e[i] and c.m[a] > 2 * (m[i] + 2 * e[i]); ok += rho[i] - 2 * e[i] * 1e15 / vol[i] < 4; t += " | density below %.1f at 2 sigma, published %.1f +- %.1f" % (s * 1e15 / vol[i], c.rho[a], c.erho[a])
        print(t)
    print("%d of %d published masses are too high by more than a factor 2 at 2 sigma and by 5 sigma; %d of %d densities are consistent with less than 4 g/cm3 (2 sigma)" % (hi, len(c), ok, len(c)))
    t = pd.read_csv(H + "test_asteroids.csv"); t = t[t.body == 33]; w = 1 / t.error**2; M = (w * t.mass_e18kg).sum() / w.sum(); l = (M * w.sum() - w * t.mass_e18kg) / (w.sum() - w); r = 1e15 / (np.pi / 6 * (z["D"][n == 33][0] * 1e3)**3); print("Polyhymnia from %d test asteroids: %.3f +- %.3f e18 kg; leaving any one out, density %.1f to %.1f g/cm3; heaviest weight %.0f percent (%d)" % (len(t), M, w.sum()**-.5, l.min() * r, l.max() * r, 100 * (w / w.sum()).max(), t.test_asteroid[w.idxmax()]))
TT = time.time()
if __name__ == "__main__":
    table()
    only = [int(sys.argv[sys.argv.index("--body") + 1])] if "--body" in sys.argv else None
    if "--table" not in sys.argv: raw(only)
    print("total %.0f s" % (time.time() - TT))
