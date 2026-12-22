"""The hypervelocity stars of the HVS Survey one by one: centre or disc of the LMC? Phase-space density of both models along the backward orbit, averaged over the measurement errors, divided by the share of ejected stars that such a survey selects.
Han et al. (2025) tested the centre only. Mock surveys from both models give the expected sum of the log ratios. Usage: lmchan.py [key=value for Sim ...]"""
import os; os.environ.setdefault("NUMBA_NUM_THREADS", "4")
import sys, re, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcsim as L; import astropy.units as u; from astropy.coordinates import SkyCoord
from scipy.stats import chi2
def table():
    """Brown et al. 2014, Table 1 (velocity, mass, luminosity, distance) with DR4 motions"""
    t = open("data/papers/1401.7342.txt").read(); R = []
    for m in re.finditer(r"^(\d+) +([\d.]+) ± ([\d.]+) +([\d.]+) +([\d.]+) +\d+ ± +\d+ +([\d.]+) ± ([\d.]+) +\d+ +([\d.]+) ± ([\d.]+) +([−+][\d.]+) ± ([\d.]+) +(\d+) ± (\d+)", t, re.M): R.append([float(x.replace("−", "-")) for x in m.groups()])
    b = pd.DataFrame(R, columns="hvs rv erv vrf g logg elogg mass emass MG eMG R eR".split()); b = b[b.hvs != 11]; h = pd.read_csv("data/dynamics/lmc/han_table1.csv"); q = pd.read_parquet("data/dynamics/lmc/han21.parquet"); b["hvs"] = b.hvs.astype(int); return b.merge(h, on="hvs").merge(q, on="source_id")
life = lambda m: 1.1e4 * np.asarray(m)**-2.65 * 350 / (1.1e4 * 3**-2.65)                 # 350 Myr at 3 Msun, 180 at 4 (Brown et al. 2014)
def select(s, x, v, m, tf, g):
    """HVS Survey: main sequence 2.5 to 4.2 Msun, 17 < g < 20.25, SDSS footprint, unbound by radial velocity"""
    c = SkyCoord(s.fr.realize_frame(SkyCoord(x=x[:, 0] * u.kpc, y=x[:, 1] * u.kpc, z=x[:, 2] * u.kpc, v_x=v[:, 0] * u.km / u.s, v_y=v[:, 1] * u.km / u.s, v_z=v[:, 2] * u.km / u.s, frame=s.fr).data)).icrs; b = c.galactic.b.deg; D = c.distance.kpc; R = np.linalg.norm(x, axis=1); vr = (x * v).sum(1) / R
    age = tf + g.uniform(0, 1, len(m)) * life(m); G_ = .3 - 7.5 * np.log10(m / 3) + 5 * np.log10(D * 100); ok = (age < life(m)) & (G_ > 17) & (G_ < 20.25) & (c.dec.deg > -4) & (c.dec.deg < 68) & (np.abs(b) > 30) & (vr > L.vesc14(R.clip(15, 150))) & (R > 15); return ok, c, D, G_
def mocks(s, kind, N, g, pw=3., lo=250., hi=1200., off=(0, 0, 0)):
    k0 = g.integers(1, s.n + 1, N); y = g.uniform(0, 1, N); sp = (lo**(1 - pw) + y * (hi**(1 - pw) - lo**(1 - pw)))**(1 / (1 - pw)); m = (2.5**-1.3 + g.uniform(0, 1, N) * (4.2**-1.3 - 2.5**-1.3))**(-1 / 1.3); x, v = s.launch(kind, N, sp, g, k0, off); x, v = s.forward(x, v, k0)
    ok, c, D, G_ = select(s, x, v, m, k0 * s.dt, g); c = c[ok]; return ok.mean(), pd.DataFrame(dict(ra=c.ra.deg, dec=c.dec.deg, D=D[ok], pmra=c.pm_ra_cosdec.value, pmdec=c.pm_dec.value, rv=c.radial_velocity.value, mass=m[ok], G=G_[ok], sp=sp[ok], tf=k0[ok] * s.dt))
def like(s, r, N, g, sig=.5, pw=3., off=(0, 0, 0), full=False):
    """densities (centre, disc) for one star r: ra dec D eD pmra pmdec epr epd corr rv erv mass"""
    D = r.D + r.eD * g.normal(size=N); a, b = g.normal(size=(2, N)); p1 = r.pmra + r.epr * a; p2 = r.pmdec + r.epd * (r.cr * a + np.sqrt(1 - r.cr**2) * b); D = np.maximum(D, 15); x, v = s.gc(np.full(N, r.ra), np.full(N, r.dec), D, p1, p2, r.rv + r.erv * g.normal(size=N)); d, q = s.back(x, v, sig=sig, pw=pw, off=off, tmax=min(float(life(r.mass)), 400.)); w = D**4 / r.D**4
    o = [(d[:, 0] * w).mean(), (d[:, 1] * w).mean(), (d[:, 2] * w).sum() / max((d[:, 1] * w).sum(), 1e-300), (d[:, 0] > 0).sum()]
    if full: c = np.cov(q[:, 3:].T); mu = q[:, 3:].mean(0); o += [chi2.sf(mu @ np.linalg.solve(c, mu), 3), np.average(q[:, 1], weights=d[:, 1] + 1e-300)]
    return o
def frame(t): return pd.DataFrame(dict(hvs=t.hvs, ra=t.ra, dec=t.dec, D=t.dh, eD=t.edh, pmra=t.pmra, pmdec=t.pmdec, epr=t.pmra_error * 1.05, epd=t.pmdec_error * 1.05, cr=t.pmra_pmdec_corr, rv=t.rv, erv=t.erv, mass=t.mass, G=t.phot_g_mean_mag))
LMC = [6, 7, 9, 10, 12, 15, 16, 22, 23, 24]                                             # LMC stars in the DR4 re-tracing, Flywheel 3f9a6fad (10 in three of its four models)
def study(s, N=300000, NM=60, pw=3., g=None, show=True, stars=None):
    g = g or np.random.default_rng(1); t = frame(table()); f = {}; M = {}
    for k in ("centre", "disc"): f[k], M[k] = mocks(s, k, 2000000 if show else 1000000, g, pw)
    n = np.log(f["centre"] / f["disc"]); R = []
    for r in t.itertuples():
        if stars and r.hvs not in stars: continue
        o = like(s, r, N, g, pw=pw, full=True); R.append(dict(hvs=r.hvs, lnR=np.log(max(o[1], 1e-300) / max(o[0], 1e-300)) + n, vdisc=o[2], nhit=o[3], pcen=o[4], tf=o[5], ldisc=np.log(max(o[1], 1e-300) / f["disc"]), lcen=np.log(max(o[0], 1e-300) / f["centre"])))
    R = pd.DataFrame(R); Z = {}
    for k in M:
        z = []; m = M[k]
        for r in m.sample(min(NM, len(m)), random_state=2).itertuples():
            q = t.iloc[(t.G - r.G).abs().argsort()[:4]].sample(1, random_state=int(g.integers(1 << 30))).iloc[0]; a, b = g.normal(size=2); e = .12; y = pd.Series(dict(ra=r.ra, dec=r.dec, D=r.D * (1 + e * g.normal()), pmra=r.pmra + q.epr * a, pmdec=r.pmdec + q.epd * (q.cr * a + np.sqrt(1 - q.cr**2) * b), epr=q.epr, epd=q.epd, cr=q.cr, rv=r.rv + q.erv * g.normal(), erv=q.erv, mass=r.mass)); y["eD"] = e * y.D
            o = like(s, y, N // 6, g, pw=pw); z.append(np.log(max(o[1], 1e-300) / max(o[0], 1e-300)) + n)
        Z[k] = np.array(z)
    return f, M, R, Z
if __name__ == "__main__":
    kw = {a.split("=")[0]: float(a.split("=")[1]) for a in sys.argv[1:]}; s = L.Sim(**kw); f, M, R, Z = study(s); pd.set_option("display.width", 250); print("selected share of ejections above 250 km/s: centre %.2e, disc %.2e" % (f["centre"], f["disc"])); R["ln"] = R.lnR; print(R.round(3).to_string())
    q = R[R.hvs.isin(LMC)]; g = np.random.default_rng(3); c = lambda z: np.percentile(np.clip(g.choice(z, (20000, len(q))), -8, 8).sum(1), [2.5, 16, 50, 84, 97.5]).round(1)
    print("sum of ln(disc/centre) over the LMC stars (each clipped to +-8): %.1f" % np.clip(q.lnR, -8, 8).sum(), "| mocks: disc", c(Z["disc"]), "centre", c(Z["centre"])); print("single mock stars, disc:", np.percentile(Z["disc"], [10, 50, 90]).round(2), "centre:", np.percentile(Z["centre"], [10, 50, 90]).round(2))
    for k in M: m = M[k]; print(k, len(m), "in the Leo box %.2f" % (m.ra.between(155, 180) & m.dec.between(-9.5, 15.5)).mean(), "RA quartiles", m.ra.quantile([.1, .25, .5, .75, .9]).round(0).tolist(), "dec", m.dec.quantile([.1, .5, .9]).round(0).tolist(), "D", m.D.quantile([.1, .5, .9]).round(0).tolist(), "flight", m.tf.quantile([.1, .5, .9]).round(0).tolist(), "ejection", m.sp.quantile([.1, .5, .9]).round(0).tolist())
