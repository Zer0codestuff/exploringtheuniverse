"""Data, forward model and fits for the LMC runaway node. Speeds of disc stars are relative to the local rotating disc."""
import os, io, time, numpy as np, pandas as pd, requests, astropy.units as u, healpy as hp; from concurrent.futures import ThreadPoolExecutor; from astropy.coordinates import SkyCoord
import lmcsim as L
K = 4.74047; HOME = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CA = HOME + "/cache/"; os.makedirs(CA, exist_ok=True)
CEN, D0, PM0, RV0 = (81.28, -69.78), 49.6, (1.858, .385), 262.2; GC = SkyCoord(*CEN, unit="deg").galactic
CL = [(100, 200), (200, 300), (300, 400), (400, 500), (500, 800)]; E = [[4, 6, 9, 14, 30], [240, 300, 400, 600, 1000, 2000], [0, 5, 10, 20, 40, 80, 180]]; SH = tuple(len(e) - 1 for e in E); EFF = .92

# ---------- data
def tap(q, name, tries=20):
    """asynchronous query of the Gaia archive, kept in cache/"""
    f = CA + name + ".parquet"
    if os.path.exists(f): return pd.read_parquet(f)
    for k in range(tries):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/async", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", QUERY=q), timeout=120); a = r.url; t0 = time.time()
            while (p := requests.get(a + "/phase", timeout=60).text.strip()) in ("QUEUED", "EXECUTING", "PENDING", "RUN"):
                time.sleep(3)
                if time.time() - t0 > 900: raise RuntimeError("slow")
            if p != "COMPLETED": raise RuntimeError(p)
            d = pd.read_csv(io.BytesIO(requests.get(a + "/results/result", timeout=300).content)); assert "source_id" in d; d.to_parquet(f); return d
        except Exception as e: time.sleep(min(20 + 20 * k, 180)); err = e
    raise RuntimeError(f"{name}: {err!r}")
def pull(field):
    """blue stars within 30 deg of the LMC, or of the mirror point (Galactic latitude reversed: same solar motion and halo, no LMC)"""
    c = GC.icrs if field == "lmc" else SkyCoord(l=GC.l, b=-GC.b, frame="galactic").icrs; px = hp.query_disc(8, hp.ang2vec(c.ra.deg, c.dec.deg, lonlat=True), np.radians(30), nest=True); S = 2**35 * 4**9; cut = "and (pmra-1.91)*(pmra-1.91)+(pmdec-0.23)*(pmdec-0.23) > 0.25" if field == "lmc" else ""
    q = lambda p: tap(f"select source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, visibility_periods_used from gaiadr4.gaia_source where source_id >= {p*S} and source_id < {(p+1)*S} and bp_rp < 0.03 and phot_g_mean_mag < 19.5 and phot_g_mean_mag > 12.5 and pmra_error < 0.4 and parallax < 4*parallax_error + 0.02 {cut}", f"{field}_{p}")
    with ThreadPoolExecutor(2) as ex: d = pd.concat(list(ex.map(q, px)), ignore_index=True)
    d["field"] = field; return d
def vec(l, b): l, b = np.radians(l), np.radians(b); return np.c_[np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], np.c_[-np.sin(l), np.cos(l), 0 * l], np.c_[-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)]
n0, e_l, e_b = vec(np.array([GC.l.deg]), np.array([GC.b.deg])); _c = SkyCoord(*CEN, unit="deg", pm_ra_cosdec=PM0[0] * u.mas / u.yr, pm_dec=PM0[1] * u.mas / u.yr).galactic; n0 = n0[0]; VL = RV0 * n0 + K * D0 * (_c.pm_l_cosb.value * e_l[0] + _c.pm_b.value * e_b[0])
def obs(d):
    """motion relative to the LMC: th = distance from its centre [deg], v = speed across the sky if the star is at D0 cos(th), phi = angle to the outward direction, pa = position angle, ds = distance from the SMC"""
    n, el, eb = vec(d.gl.values, d.gb.values); d["th"] = np.degrees(np.arccos((n @ n0).clip(-1, 1))); w = (n @ n0)[:, None] * n - n0; w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(n, w); pm = d.ml.values[:, None] * el + d.mb.values[:, None] * eb; f = 1 / np.cos(np.radians(d.th))
    d["x"] = (pm * w).sum(1) - VL @ w.T / K / D0 * f; d["y"] = (pm * p).sum(1) - VL @ p.T / K / D0 * f; d["v"] = np.hypot(d.x, d.y) * K * D0 / f; d["phi"] = np.degrees(np.arctan2(d.y, d.x)); r = np.radians; a, de = r(d.ra - CEN[0]), r(d.dec)
    d["pa"] = np.degrees(np.arctan2(np.sin(a) * np.cos(de), np.cos(r(CEN[1])) * np.sin(de) - np.sin(r(CEN[1])) * np.cos(de) * np.cos(a))) % 360; d["ds"] = np.degrees(np.arccos(np.clip(np.sin(de) * np.sin(r(-72.8)) + np.cos(de) * np.cos(r(-72.8)) * np.cos(r(d.ra - 13.2)), -1, 1))); return d
def sample():
    d = pd.concat([pull("lmc"), pull("mir")], ignore_index=True); d["G"] = d.phot_g_mean_mag; d["ep"] = np.sqrt((d.pmra_error**2 + d.pmdec_error**2) / 2) * np.where(d.ruwe > 1.2, 1.3, 1.05)
    d = d[(d.bp_rp > -.5) & (d.ruwe < 1.4) & (d.ipd_frac_multi_peak < 10) & (d.parallax + .03 < 3 * d.parallax_error) & (d.visibility_periods_used > 12) & (d.ep < .25)].copy()
    q = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg, pm_ra_cosdec=d.pmra.values * u.mas / u.yr, pm_dec=d.pmdec.values * u.mas / u.yr).galactic; s = np.where(d.field == "mir", -1, 1); d["gl"], d["gb"], d["ml"], d["mb"] = q.l.deg, q.b.deg * s, q.pm_l_cosb.value, q.pm_b.value * s; d["ra0"], d["dec0"] = d.ra, d.dec
    c = SkyCoord(l=d.gl.values * u.deg, b=d.gb.values * u.deg, frame="galactic").icrs; d["ra"], d["dec"] = c.ra.deg, c.dec.deg; d = obs(d); return d[(d.v > 120) & d.th.between(4, 31) & (d.ds > 6)].reset_index(drop=True)
def dust():
    os.makedirs(CA + "sfd", exist_ok=True)
    for p in ("ngp", "sgp"):
        f = CA + f"sfd/SFD_dust_4096_{p}.fits"
        if not os.path.exists(f): open(f, "wb").write(requests.get(f"https://github.com/kbarbary/sfddata/raw/master/SFD_dust_4096_{p}.fits", timeout=600).content)
    from dustmaps.sfd import SFDQuery; return SFDQuery(CA + "sfd")

# ---------- ejected stars
life = lambda m: np.exp(np.interp(np.log(m), np.log([2, 2.5, 3, 4, 5, 6, 8, 10, 12]), np.log([1000, 580, 350, 180, 105, 70, 38, 25, 18])))      # main-sequence lifetime [Myr]
class Runs:
    def __init__(r, stars, dustmap): o = stars[stars.field == "lmc"].sort_values("G"); r.eg, r.ee, r.Q = o.G.values, o.ep.values, dustmap
    def __call__(r, s, kind, lo, hi, n, g, pw=0.):
        """n ejections spread evenly over s.T, 2 to 12 Msun (Salpeter), speeds as v^pw. Returns the stars near the LMC with measured motions, and those that pass the HVS Survey selection"""
        k0 = g.integers(1, s.n + 1, n); y = g.uniform(0, 1, n); sp = lo * (hi / lo)**y if pw == -1 else (lo**(pw + 1) + y * (hi**(pw + 1) - lo**(pw + 1)))**(1 / (pw + 1)); m = (2**-1.3 + g.uniform(0, 1, n) * (12**-1.3 - 2**-1.3))**(-1 / 1.3); T = life(m); age = g.uniform(0, 1, n) * T + k0 * s.dt; ok = age < T; k0, sp, m, T, age = k0[ok], sp[ok], m[ok], T[ok], age[ok]; n_ = len(m)
        if kind == "mw": a, f, e = g.gamma(2, 2.6, n_), g.uniform(0, 2 * np.pi, n_), g.normal(size=(n_, 3)); e /= np.linalg.norm(e, axis=1)[:, None]; x = np.c_[a * np.cos(f), a * np.sin(f), g.normal(0, .08, n_)]; v = np.c_[235 * np.sin(f), -235 * np.cos(f), 0 * f] * np.minimum(a / 2, 1)[:, None] + e * sp[:, None]
        else: x, v = s.launch(kind, n_, sp, g, k0)
        x, v = s.forward(x, v, k0); c = SkyCoord(s.fr.realize_frame(SkyCoord(x=x[:, 0] * u.kpc, y=x[:, 1] * u.kpc, z=x[:, 2] * u.kpc, v_x=v[:, 0] * u.km / u.s, v_y=v[:, 1] * u.km / u.s, v_z=v[:, 2] * u.km / u.s, frame=s.fr).data)).icrs; D = c.distance.kpc; b = c.galactic; ebv = r.Q(b); G0 = 1.9 - 8 * np.log10(m / 2) - .6 * age / T + 5 * np.log10(D * 100); G = G0 + 2.4 * ebv
        d = pd.DataFrame(dict(ra=c.ra.deg, dec=c.dec.deg, gl=b.l.deg, gb=b.b.deg, D=D, rv=c.radial_velocity.value, m=m, tf=k0 * s.dt, sp=sp, G=G, R=np.linalg.norm(x, axis=1), pmra=c.pm_ra_cosdec.value, pmdec=c.pm_dec.value)); d["vr"] = (x * v).sum(1) / d.R; d["bp_rp"] = np.interp(np.log10(m), np.log10([2, 2.5, 3, 4, 6, 10, 12]), [.0, -.06, -.10, -.16, -.23, -.30, -.32]) + .06 * age / T + 1.2 * ebv + g.normal(0, .02, n_)
        sg = r.ee[(np.searchsorted(r.eg, G) + g.integers(-30, 31, n_)).clip(0, len(r.eg) - 1)]; d["ml0"], d["mb0"] = b.pm_l_cosb.value, b.pm_b.value; d["ml"], d["mb"] = d.ml0 + g.normal(0, sg), d.mb0 + g.normal(0, sg)
        sv = (d.m > 2.5) & (d.m < 4.2) & (G0 > 17) & (G0 < 20.25) & (d.dec > -4) & (d.dec < 68) & (np.abs(d.gb) > 30) & (d.R > 15) & (d.vr > L.vesc14(d.R.clip(15, 150))); near = (G < 19.6) & (G > 12.4) & (d.bp_rp < .04); return obs(d[near].copy()), d[sv].copy()

# ---------- fits
BG = tuple((i, i) for i in range(5))                                   # speed bins that share one background amplitude
SMC = 7.                                                          # radius of the mask around the SMC [deg]
def inside(d, lim=(12.5, 19.5)): return d[(d.ds > SMC) & (d.bp_rp < .03) & d.G.between(*lim) & d.th.between(4, 30)]
def hist(d, lim=(12.5, 19.5)): d = inside(d, lim); return np.histogramdd(np.c_[d.th, d.v, np.abs(d.phi)], E)[0]
def em(h, T, n=2500, fixed=0.):
    """Poisson fit of the amplitudes of the templates T to the counts h"""
    S = T.sum(1); A = T / S.clip(1e-9)[:, None]; w = np.where(S > 0, h.sum() / len(T), 0.)
    for _ in range(n): w = w * (A @ (h / (w @ A + fixed).clip(1e-12)))
    m = w @ A + fixed; return w, 2 * (m - h * np.log(m.clip(1e-12))).sum()
class Fit:
    """five ejection-speed classes from the disc + SMC runaways + mirror background (free in every speed bin: the mirror field has up to 2.6 times more background than the LMC field), with or without a central source"""
    def __init__(f, s, stars, runs, n=400000, seed=5, lim=(12.5, 19.5), law=(500, 1200, -1)):
        g = np.random.default_rng(seed); f.s, f.n, f.o = s, n, stars; f.h, hB = (hist(stars[stars.field == F], lim) for F in ("lmc", "mir")); f.hB = hB; f.near, f.sv = {}, {}
        for c in CL: f.near[c], f.sv[c] = runs(s, "disc", *c, n, g)
        f.near["smc"], _ = runs(s, "smc", 100, 450, n // 2, g); f.near["cen"], f.sv["cen"] = runs(s, "centre", law[0], law[1], n // 2, g, pw=law[2]); H = lambda k: hist(f.near[k], lim).ravel()
        b = hB + .25 * hB.mean(0, keepdims=True) + .02; B = [np.where((np.arange(5) >= i)[None, :, None] & (np.arange(5) <= j)[None, :, None], b, 0).ravel() for i, j in BG]
        f.D, f.S, f.C, f.B = np.array([H(c) for c in CL]), H("smc")[None], H("cen")[None], np.array(B); f.rate = np.array([len(f.sv[c]) for c in CL]) / f.D.sum(1) / EFF; f.need = 9.5 / len(f.sv["cen"]) * f.C.sum() * EFF
    def fit(f, h=None, classes=range(5), centre=False, n=2500): return em(f.h.ravel() if h is None else h, np.vstack([f.D[list(classes)], f.S, f.B] + ([f.C] if centre else [])), n)
    def limit(f, t, h=None):
        """likelihood profile of the number of stars with template t: best value, 95% upper limit"""
        T = np.vstack([f.D, f.S, f.B]); h = f.h.ravel() if h is None else h; ns, F = np.r_[0, 1, 2, 3, np.arange(4, 130, 2)], []
        for k in ns:
            F.append(em(h, T, 4000, k * t / t.sum())[1])
            if F[-1] > min(F) + 6: break
        F = np.array(F); i = F.argmin(); f.gain = F[0] - F[i]; return ns[i], np.interp(F[i] + 2.71, F[i:], ns[i:len(F)])
