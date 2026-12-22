"""Refit of the blue stars near the LMC with lmcsim.py: ejection-speed classes from the disc, a central source, the SMC and the mirror background; carried forward to the HVS Survey and to the Milky Way disc.
Speeds are relative to the local rotating disc. Motion errors are drawn from the observed stars of the same magnitude. Usage: lmcnew.py [key=value for Sim ...]"""
import os; os.environ.setdefault("NUMBA_NUM_THREADS", "4")
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcsim as L, lmcnear as N; import astropy.units as u; from astropy.coordinates import SkyCoord; from dustmaps.sfd import SFDQuery
Q = SFDQuery("data/dust/sfd"); CL = [(100, 200), (200, 300), (300, 400), (400, 500), (500, 800)]; E = [[4, 6, 9, 14, 30], [240, 300, 400, 600, 1000, 2000], [0, 5, 10, 20, 40, 80, 180]]; SH = tuple(len(e) - 1 for e in E)
life = lambda m: np.exp(np.interp(np.log(m), np.log([2, 2.5, 3, 4, 5, 6, 8, 10, 12]), np.log([1000, 580, 350, 180, 105, 70, 38, 25, 18])))
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); q["fld"] = q.field; c = SkyCoord(l=q.gl.values * u.deg, b=q.gb.values * u.deg, frame="galactic").icrs; q["ra"], q["dec"], q["G"] = c.ra.deg, c.dec.deg, q.phot_g_mean_mag; eo = q[q.fld == "lmc"].sort_values("G"); eg, ee = eo.G.values, eo.ep.values; q = q[["fld", "source_id", "ra", "dec", "gl", "gb", "ml", "mb", "G", "bp_rp"]]
def obs(d):
    """observables relative to the LMC (fixed definition, the same for stars and models)"""
    nn, el, eb = N.vec(d.gl.values, d.gb.values); n0 = N.n0[0]; d["th"] = np.degrees(np.arccos((nn @ n0).clip(-1, 1))); w = -(n0 - (nn @ n0)[:, None] * nn); w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(nn, w); pm = d.ml.values[:, None] * el + d.mb.values[:, None] * eb; f = 1 / np.cos(np.radians(d.th))
    d["x"] = (pm * w).sum(1) - N.VL @ w.T / N.K / N.DL * f; d["y"] = (pm * p).sum(1) - N.VL @ p.T / N.K / N.DL * f; d["v"] = np.hypot(d.x, d.y) * N.K * N.DL / f; d["phi"] = np.degrees(np.arctan2(d.y, d.x)); r = np.radians
    d["pa"] = np.degrees(np.arctan2(np.sin(r(d.ra - 81.28)) * np.cos(r(d.dec)), np.cos(r(-69.78)) * np.sin(r(d.dec)) - np.sin(r(-69.78)) * np.cos(r(d.dec)) * np.cos(r(d.ra - 81.28)))) % 360; d["ds"] = np.degrees(np.arccos(np.clip(np.sin(r(d.dec)) * np.sin(r(-72.8)) + np.cos(r(d.dec)) * np.cos(r(-72.8)) * np.cos(r(d.ra - 13.2)), -1, 1))); return d
def inside(d, lim=(12.5, 19.5)): return d[(d.ds > 7) & (d.bp_rp < .03) & d.G.between(*lim) & d.th.between(4, 30)]
def hist(d, lim=(12.5, 19.5)): d = inside(d, lim); return np.histogramdd(np.c_[d.th, d.v, np.abs(d.phi)], E)[0]
def run(s, kind, lo, hi, n, g, pw=0., off=(0, 0, 0)):
    """n ejections spread evenly over s.T, 2 to 12 Msun (Salpeter); returns stars near the LMC and stars passing the HVS Survey selection"""
    k0 = g.integers(1, s.n + 1, n); y = g.uniform(0, 1, n); sp = lo * (hi / lo)**y if pw == -1 else (lo**(pw + 1) + y * (hi**(pw + 1) - lo**(pw + 1)))**(1 / (pw + 1)); m = (2**-1.3 + g.uniform(0, 1, n) * (12**-1.3 - 2**-1.3))**(-1 / 1.3); T = life(m); age = g.uniform(0, 1, n) * T + k0 * s.dt; ok = age < T; k0, sp, m, T, age = k0[ok], sp[ok], m[ok], T[ok], age[ok]
    if kind == "mw":                                              # disc of the Milky Way: exponential 2.6 kpc, 235 km/s
        r = g.gamma(2, 2.6, len(m)); f = g.uniform(0, 2 * np.pi, len(m)); x = np.c_[r * np.cos(f), r * np.sin(f), g.normal(0, .08, len(m))]; e = g.normal(size=(len(m), 3)); e /= np.linalg.norm(e, axis=1)[:, None]; v = np.c_[235 * np.sin(f), -235 * np.cos(f), 0 * f] * np.minimum(r / 2, 1)[:, None] + e * sp[:, None]
    else: x, v = s.launch(kind, len(m), sp, g, k0, off)
    x, v = s.forward(x, v, k0); c = SkyCoord(s.fr.realize_frame(SkyCoord(x=x[:, 0] * u.kpc, y=x[:, 1] * u.kpc, z=x[:, 2] * u.kpc, v_x=v[:, 0] * u.km / u.s, v_y=v[:, 1] * u.km / u.s, v_z=v[:, 2] * u.km / u.s, frame=s.fr).data)).icrs; D = c.distance.kpc; b = c.galactic; ebv = Q(b); G0 = 1.9 - 8 * np.log10(m / 2) - .6 * age / T + 5 * np.log10(D * 100); G = G0 + 2.4 * ebv
    d = pd.DataFrame(dict(ra=c.ra.deg, dec=c.dec.deg, gl=b.l.deg, gb=b.b.deg, D=D, rv=c.radial_velocity.value, m=m, tf=k0 * s.dt, sp=sp, G=G, G0=G0, R=np.linalg.norm(x, axis=1), pmra=c.pm_ra_cosdec.value, pmdec=c.pm_dec.value)); d["vr"] = (x * v).sum(1) / d.R; d["bp_rp"] = np.interp(np.log10(m), np.log10([2, 2.5, 3, 4, 6, 10, 12]), [.0, -.06, -.10, -.16, -.23, -.30, -.32]) + .06 * age / T + 1.2 * ebv + g.normal(0, .02, len(m))
    j = (np.searchsorted(eg, G) + g.integers(-30, 31, len(G))).clip(0, len(eg) - 1); sg = ee[j]; d["ml0"], d["mb0"] = b.pm_l_cosb.value, b.pm_b.value; d["ml"] = d.ml0 + g.normal(0, sg); d["mb"] = d.mb0 + g.normal(0, sg)
    sv = m.__gt__(2.5) & (m < 4.2) & (G0 > 17) & (G0 < 20.25) & (d.dec > -4) & (d.dec < 68) & (np.abs(d.gb) > 30) & (d.vr > L.vesc14(d.R.clip(15, 150))) & (d.R > 15); near = d[(G < 19.6) & (G > 12.4) & (d.bp_rp < .04)].copy(); return obs(near), d[sv].copy()
def em(h, T, n=2500, w=None):
    S = T.sum(1); A = T / S[:, None]; w = np.full(len(T), h.sum() / len(T)) if w is None else w
    for _ in range(n): w = w * (A @ (h / (w @ A).clip(1e-12)))
    m = w @ A; return w, 2 * (m - h * np.log(m.clip(1e-12))).sum()
def bgs(hB):
    b = hB + .25 * hB.mean(0, keepdims=True) + .02; T = []
    for j in ((0, 1), (2, 3), (4, 4)): x = np.zeros_like(b); x[:, j[0]:j[1] + 1] = b[:, j[0]:j[1] + 1]; T.append(x.ravel())
    return np.array(T)
class Fit:
    def __init__(f, s, n=400000, seed=5, lim=(12.5, 19.5), law=(500, 1200, -1)):
        g = np.random.default_rng(seed); f.s, f.n, f.lim, f.g = s, n, lim, g; o = obs(q.copy()); f.o = o; f.h, f.hB = hist(o[o.fld == "lmc"], lim), hist(o[o.fld == "mir"], lim); f.near, f.sv = {}, {}
        for c in CL: f.near[c], f.sv[c] = run(s, "disc", *c, n, g)
        f.near["smc"], _ = run(s, "smc", 100, 450, n // 2, g); f.near["cen"], f.sv["cen"] = run(s, "centre", law[0], law[1], n // 2, g, pw=law[2])
        f.D = np.array([hist(f.near[c], lim).ravel() for c in CL]); f.S = hist(f.near["smc"], lim).ravel()[None]; f.C = hist(f.near["cen"], lim).ravel()[None]; f.B = bgs(f.hB); f.ns = np.array([len(f.sv[c]) for c in CL]); f.nc = len(f.sv["cen"])
    def fit(f, h=None, classes=range(5), centre=False, n=2500, keep=1.):
        h = f.h.ravel() if h is None else h; T = np.vstack([f.D[list(classes)], f.S, f.B] + ([f.C] if centre else [])) * keep; j = h * keep + T.sum(0) > 0; T = T[:, j]; ok = T.sum(1) > 0; w = np.zeros(len(T)); w_, l = em((h * keep)[j] if np.ndim(keep) else h[j], T[ok], n); w[ok] = w_; return w, l, T
EFF = .92                                                         # share of blue stars that pass the quality cuts
if __name__ == "__main__":
    kw = {a.split("=")[0]: float(a.split("=")[1]) for a in sys.argv[1:]}; s = L.Sim(**kw); f = Fit(s); g = np.random.default_rng(8); print("Sim", kw, "a %.1f" % s.a, "pericentre %.0f Myr ago" % s.tperi); w, l, T = f.fit(); wc, lc, Tc = f.fit(centre=True); k = f.ns / f.D.sum(1) / EFF
    print("classes [km/s]", CL); print("stars near the LMC", w[:5].round(1), "SMC %.1f" % w[5], "background", w[6:].round(0), "| with a central source: %.1f, gain %.2f" % (wc[-1], l - lc)); print("HVS Survey stars supplied", (w[:5] * k).round(2), "sum %.1f" % (w[:5] * k).sum())
    for nm, cl in (("up to 200", [0]), ("up to 300", [0, 1]), ("up to 400", [0, 1, 2]), ("up to 500", [0, 1, 2, 3])): w1, l1, _ = f.fit(classes=cl); print("   only ejection speeds", nm, ": worse by delta(-2 ln L) = %.1f" % (l1 - l), w1[:len(cl)].round(0))
    m = np.array([hist(f.near[c]).reshape(SH)[:, :, :3].sum((0, 2)) / f.D[i].sum() for i, c in enumerate(CL)]) * w[:5, None]; print("outward stars (phi < 20) per speed bin", E[1][:4], "...: LMC", f.h[:, :, :3].sum((0, 2)), "mirror", f.hB[:, :, :3].sum((0, 2)), "model by class"); print(m.round(1))
    R = []
    for _ in range(100): b = g.poisson(f.h.ravel()).astype(float); x = f.fit(b, centre=True, n=900)[0]; y = f.fit(b, n=900)[0]; R.append((*(y[:5] * k), x[-1], *y[:5]))
    R = np.array(R); p = lambda x: "%.1f (68%% %.1f to %.1f, 95%% %.1f to %.1f)" % (np.median(x), *np.percentile(x, [16, 84, 2.5, 97.5])); print("bootstrap: supply", p(R[:, :5].sum(1)), "| central stars", p(R[:, 5]), "| ejected at more than 300 km/s, near", p(R[:, 8:].sum(1)), "| more than 500", p(R[:, 10])); print("one central source that supplies 9.5 survey stars puts %.0f stars near the LMC" % (9.5 / f.nc * f.C.sum() * EFF))
