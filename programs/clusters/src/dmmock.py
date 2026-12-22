"""Mock NGC 3201 for the dark halo test: test stars in a fixed star cluster (+ dark halo) that moves on the cluster's orbit through the Milky Way (tides, potential escapers and tails included),
observed like the real one (depth, bulk motion, real errors, same number of stars), then dmjeans.run. dmmock.py make seed -> hidden Md50 in mocks/<seed>.key ; dmmock.py fit seeds"""
import sys, os, json, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src"]; from numba import njit, prange; import dmjeans as J, dmprof as M
MS = {"NGC_3201": 1.6e5}; G = 4.30091e-6; KMS = 1.0227  # kpc units; 1 km/s = 1.0227e-3 kpc/Myr
@njit(cache=True, fastmath=True)
def amw(x, y, z):
    R2 = x * x + y * y; B = np.sqrt(z * z + .28 ** 2); D = (R2 + (3 + B) ** 2) ** -1.5 * 4.30091e-6 * 6.8e10; r = np.sqrt(R2 + z * z) + 1e-9; h = 4.30091e-6 * (5e9 / (r * (r + .5) ** 2) + 9.5e11 / (np.log(1 + 13.) - 13 / 14.) * (np.log(1 + r / 16.) - (r / 16.) / (1 + r / 16.)) / r ** 3)
    return -x * (D + h), -y * (D + h), -z * (D * (3 + B) / B + h)
@njit(cache=True, fastmath=True)
def run(X, V, c, u, tab, lr0, dl, nst, dt, f):                         # leapfrog; X, V absolute in kpc and km/s; f = kpc per (km/s Myr)
    n = len(X); m = len(tab); f = 1.0227e-3
    for s in range(nst):
        for k in range(3): c[k] += .5 * dt * f * u[k]
        a = amw(c[0], c[1], c[2])
        for i in range(n):
            x, y, z = X[i, 0] + .5 * dt * f * V[i, 0], X[i, 1] + .5 * dt * f * V[i, 1], X[i, 2] + .5 * dt * f * V[i, 2]; b = amw(x, y, z); p, q, w = x - c[0], y - c[1], z - c[2]; r = np.sqrt(p * p + q * q + w * w) + 1e-7; l = (np.log(r) - lr0) / dl; j = min(max(int(l), 0), m - 2); h = min(max(l - j, 0.), 1.); Me = tab[j] * (1 - h) + tab[j + 1] * h
            if l < 0: Me = tab[0] * np.exp(3 * l * dl)
            g = -4.30091e-6 * Me / r ** 3; V[i, 0] += dt * f * (b[0] + g * p); V[i, 1] += dt * f * (b[1] + g * q); V[i, 2] += dt * f * (b[2] + g * w); X[i, 0] = x + .5 * dt * f * V[i, 0]; X[i, 1] = y + .5 * dt * f * V[i, 1]; X[i, 2] = z + .5 * dt * f * V[i, 2]
        for k in range(3): u[k] += dt * f * a[k]; c[k] += .5 * dt * f * u[k]
def frame(q):
    from astropy.coordinates import SkyCoord, Galactocentric; import astropy.units as U; from kin import GC
    s = SkyCoord(ra=q.ra * U.deg, dec=q.dec * U.deg, distance=q.D * U.kpc, pm_ra_cosdec=q.pmra * U.mas / U.yr, pm_dec=q.pmdec * U.mas / U.yr, radial_velocity=q.rv * U.km / U.s).transform_to(GC); return np.array([s.x.value, s.y.value, s.z.value]), np.array([s.v_x.to_value("km/s"), s.v_y.to_value("km/s"), s.v_z.to_value("km/s")])
def make(name, seed, choices=(0, 0, 3e4, 1e5, 2e5, 5e5), n=26000, T=2500., dt=.1, md=None):
    r = np.random.default_rng(seed); q = M.T.loc[name]; d, _ = M.load(name, float(os.environ.get("GM", 18))); pn, _, _ = J.density(d, q); md = float(r.choice(choices)) if md is None else md; Ms = MS.get(name, .85 * q.M); rg = J.rg; rt = q.rJnow; Me = Ms * J.mstar(q, pn, 1., rt) + md * np.minimum(rg / 50, 4.) ** 2
    v = J.nu(pn, rg, rt); y = v * rg ** 2; c = np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(rg))]; c /= c[-1]; R = np.interp(r.uniform(size=n), c, rg); g = J.G * Me / rg ** 2; z = v * g; s2 = np.r_[np.cumsum((.5 * (z[1:] + z[:-1]) * np.diff(rg))[::-1])[::-1], 0] / v.clip(1e-30); sg = np.sqrt(np.interp(R, rg, s2)); u = r.normal(size=(n, 3)); e = r.normal(size=(n, 3)); e /= np.linalg.norm(e, axis=1)[:, None]; phi = -np.r_[np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(rg))[::-1])[::-1], 0]; ve = np.sqrt(-2 * (np.interp(R, rg, phi) - np.interp(rt, rg, phi)).clip(max=0)); U = u * sg[:, None]; sp = np.linalg.norm(U, axis=1); U *= np.minimum(1, .95 * ve / sp)[:, None]
    c0, u0 = frame(q); ns = int(T / dt); c, w = c0.copy(), -u0.copy(); X = np.zeros((1, 3)) + 50; run(X, X * 0, c, w, Me, J.LG[0] + np.log(1e-3), J.LG[1] - J.LG[0], ns, dt, 0.); w = -w; X = c + e * R[:, None] * 1e-3; V = w + U; run(X, V, c, w, Me, J.LG[0] + np.log(1e-3), J.LG[1] - J.LG[0], ns, dt, 0.); err = np.linalg.norm(c - c0) * 1e3
    # observe: transform relative positions and velocities to the sky at the true place
    from astropy.coordinates import SkyCoord, ICRS; import astropy.units as Un; from kin import GC; X = X - c + c0; V = V - w + u0; import astropy.coordinates as ac
    s = SkyCoord(x=X[:, 0] * Un.kpc, y=X[:, 1] * Un.kpc, z=X[:, 2] * Un.kpc, v_x=V[:, 0] * Un.km / Un.s, v_y=V[:, 1] * Un.km / Un.s, v_z=V[:, 2] * Un.km / Un.s, frame=GC).transform_to(ICRS()); o = pd.DataFrame(dict(ra=s.ra.deg, dec=s.dec.deg, pmra=s.pm_ra_cosdec.to_value(Un.mas / Un.yr), pmdec=s.pm_dec.to_value(Un.mas / Un.yr), dist=s.distance.kpc, bound=np.linalg.norm(X - c0, axis=1) * 1e3))
    a, b = np.radians(q.ra), np.radians(q.dec); A, B = np.radians(o.ra), np.radians(o.dec); o["r"] = np.arccos(np.clip(np.sin(B) * np.sin(b) + np.cos(B) * np.cos(b) * np.cos(A - a), -1, 1)) * q.D * 1e3
    real = d[d.r > .8 * q.rhm]; nreal = (real.r < rt).sum(); o = o[o.r.between(.8 * q.rhm, 1.3 * rt)]; f = min(1, nreal / (o.r < rt).sum()); o = o.sample(frac=f, random_state=seed); k = d.sample(len(o), replace=True, random_state=seed)
    for x in ("pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag"): o[x] = k[x].values
    kt = r.uniform(1.05, 1.25); L = r.normal(size=(len(o), 2)); rho = o.pmra_pmdec_corr.values; o["pmra"] += kt * o.pmra_error * L[:, 0]; o["pmdec"] += kt * o.pmdec_error * (rho * L[:, 0] + np.sqrt(1 - rho ** 2) * L[:, 1]); o["k"] = kt; os.makedirs("data/clusters/dm/mocks", exist_ok=True); o.to_parquet(f"data/clusters/dm/mocks/{name}_{seed}.parquet"); json.dump(dict(Md50=md, k=kt, orbit_return_pc=err, f=f, nreal=int(nreal)), open(f"data/clusters/dm/mocks/{name}_{seed}.key", "w")); print(seed, "stars", len(o), "sampled fraction %.2f" % f, "orbit closes to %.3f pc" % err, flush=True)
def polar(o, q):
    """same transformation as dmprof.load"""
    a0, d0 = np.radians(q.ra), np.radians(q.dec); a, b = np.radians(o.ra.values), np.radians(o.dec.values); d = o.copy(); KM = M.KM
    tr = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1))
    e, no, r = tr(a0, d0); E, N, R = tr(a, b); V = KM * q.D * (q.pmra * e + q.pmdec * no) + q.rv * r; ex, ey = E @ V / KM / q.D, N @ V / KM / q.D; ph = np.arctan2(R @ e, R @ no); d["ph"] = ph; u, v = (d.pmra - ex) * KM * q.D, (d.pmdec - ey) * KM * q.D; s, c = np.sin(ph), np.cos(ph); d["vr"], d["vt"] = u * s + v * c, u * c - v * s
    d["er"] = KM * q.D * np.sqrt((s * d.pmra_error) ** 2 + (c * d.pmdec_error) ** 2 + 2 * s * c * d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error); d["et"] = KM * q.D * np.sqrt((c * d.pmra_error) ** 2 + (s * d.pmdec_error) ** 2 - 2 * s * c * d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error); return d
if __name__ == "__main__":
    name = sys.argv[2]
    for s in sys.argv[3].split(","):
        if sys.argv[1] == "make": make(name, int(s), md=float(os.environ["MD"]) if "MD" in os.environ else None)
        else:
            q = M.T.loc[name]; o = polar(pd.read_parquet(f"data/clusters/dm/mocks/{name}_{s}.parquet"), q); O, p, tab, pn = J.run(name, k=1.15, data=(o, q), verbose=False, steps=1200); a = O["darkfree"]; print(s, "s1d outer", np.sqrt((p.sr ** 2 + p.st ** 2) / 2).tail(4).round(2).tolist(), f"M {a['M'][1]:.3g} chi2 stars {O['stars']['chi2']:.1f}/{O['ndata']} dark {a['Md50'][2]/1e3:.0f} [{a['Md50'][1]/1e3:.0f}, {a['Md50'][3]/1e3:.0f}] 95% < {a['Md50'][4]/1e3:.0f}", flush=True)
