"""Goal K, forecast. python wanderfc.py null|inject <region>      real star lists of 20 random pixels per region; the real (unmirrored) map is NEVER made here.
null: mirrored pattern on the real stars -> number of false peaks against T. inject: lenses put into the real star lists, scored at the true place."""
import sys, os, glob; sys.path[:0] = ["programs/lensing", "."]; import numpy as np, pandas as pd, healpy as hp; from scipy.spatial import cKDTree; from astropy.coordinates import SkyCoord; import wanderlib as W
OUT = "data/lensing/wander"; CAP, RAD, RMIN, STEP = 16., 12., .7, .5; DS = dict(bulge=(None, 1.6), disc=(None, 1.6), high=(None, 1.), lmc=(49.6, 0), smc=(62.4, 0)); SMAX = dict(bulge=8.2)
def field(name):
    r = name.split("_")[0]; d = pd.read_parquet(f"{OUT}/{name}.parquet"); ra0, de0 = hp.pix2ang(256, int(name.split("_")[-1]), nest=True, lonlat=True)
    d["x"] = ((d.ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(d.dec)) * 3600; d["y"] = (d.dec - de0) * 3600; d = d.drop_duplicates("source_id"); n0 = len(d); allpos = d[["x", "y"]].values; d = d[d.pmra.notna() & d.phot_g_mean_mag.notna()].reset_index(drop=True)
    far, L = DS[r]
    d["D"] = far if far else W.dist(d.parallax.values, np.maximum(d.parallax_error.values, .02), L)
    if r == "bulge": d.loc[d.parallax < 3 * d.parallax_error, "D"] = 8.2
    # residual motion and its scatter in cells of brightness and distance
    g = pd.cut(d.phot_g_mean_mag, [0, 17, 18, 18.7, 19.3, 19.8, 20.3, 20.7, 22], labels=False).fillna(7).astype(int); q = pd.qcut(d.D.rank(method="first"), 5, labels=False) if not far else pd.Series(0, index=d.index); mad = lambda x: 1.4826 * np.median(abs(x - np.median(x)))
    r_, s2 = np.zeros(len(d), complex), np.zeros(len(d))
    for k, i in d.groupby([g, q]).indices.items():
        if len(i) < 12: i0 = np.where(g == k[0])[0]
        else: i0 = i
        e2 = (d.pmra_error.values[i] ** 2 + d.pmdec_error.values[i] ** 2) / 2; a, b = d.pmra.values, d.pmdec.values; r_[i] = a[i] - np.median(a[i0]) + 1j * (b[i] - np.median(b[i0])); t = (mad(a[i0]) ** 2 + mad(b[i0]) ** 2) / 2; s2[i] = np.maximum(t - np.median((d.pmra_error.values[i0] ** 2 + d.pmdec_error.values[i0] ** 2) / 2), .1 ** 2 if far else .3 ** 2) + e2
    acc, sa2 = np.zeros(len(d), complex), np.full(len(d), -1.)
    if os.path.exists(f"{OUT}/dr3_{name}.parquet"):
        o = pd.read_parquet(f"{OUT}/dr3_{name}.parquet"); o = o[o.pmra.notna()]; X = np.c_[((o.ra - ra0 + 180) % 360 - 180) * np.cos(np.radians(o.dec)) * 3600 + 1.5e-3 * o.pmra, (o.dec - de0) * 3600 + 1.5e-3 * o.pmdec]; h, j = cKDTree(X).query(d[["x", "y"]].values)
        ok = (h < .05) & (abs(o.phot_g_mean_mag.values[j] - d.phot_g_mean_mag.values) < .3); da, db = d.pmra.values - o.pmra.values[j], d.pmdec.values - o.pmdec.values[j]; v = np.maximum((o.pmra_error.values[j] ** 2 + o.pmdec_error.values[j] ** 2 - d.pmra_error.values ** 2 - d.pmdec_error.values ** 2) / 2, .02 ** 2)
        gi = g.values; k2 = np.ones(len(d))
        for b in range(8):
            i = np.where(ok & (gi == b))[0]
            if len(i) > 20: k2[i] = max(1, ((mad(da[i] / np.sqrt(v[i])) ** 2 + mad(db[i] / np.sqrt(v[i])) ** 2) / 2)); da[i] -= np.median(da[i]); db[i] -= np.median(db[i])
        acc[ok] = (da + 1j * db)[ok] / 1.5; sa2[ok] = (v * k2)[ok] / 2.25
    return dict(d=d, r=r_, s2=s2, a=acc, a2=sa2, z=d.x.values + 1j * d.y.values, allpos=allpos, n0=n0, ra0=ra0, de0=de0, region=r)
def names(r): return sorted(os.path.basename(f)[:-8] for f in glob.glob(f"{OUT}/{r}_*.parquet"))
if __name__ == "__main__":
    mode, reg = sys.argv[1:3]; RAD = 12. if reg == "bulge" else 25.
    if mode == "null":
        O = []
        for n in names(reg):
            f = field(n); x, y = f["z"].real, f["z"].imag; x0, y0 = x.min(), y.min(); nx, ny = int(np.ptp(x) / STEP), int(np.ptp(y) / STEP); T = W.scan(f["z"], f["r"], f["s2"], f["a"], f["a2"], x0, y0, nx, ny, STEP, RAD, RMIN, CAP, True)
            for k, m in (("motion", T[0]), ("acceleration", T[1]), ("both", T[0] + T[1])):
                p = W.peaks(m, STEP, 20.); O.append(pd.DataFrame(dict(field=n, kind=k, x=p[:, 0] + x0, y=p[:, 1] + y0, T=p[:, 2])))
            q = [np.sort(o["T"].values)[::-1][:3].round(1) if len(o) else [] for o in O[-3:]]; print(n, len(x), "stars", "scatter %.2f" % np.sqrt(np.median(f["s2"])), "acc err %.2f" % np.sqrt(np.median(f["a2"][f["a2"] > 0])), "acc share %.2f" % (f["a2"] > 0).mean(), "top motion", q[0], "acc", q[1], "both", q[2], flush=True)
        pd.concat(O).to_parquet(f"{OUT}/res_null_{reg}.pq")
    else:
        rg = np.random.default_rng(77); t = np.linspace(-2.75, 2.75, 23); t3 = t < 0.05; LM = np.arange(3, 7.01, .5); O = []; far = DS[reg][0] or 9.; DG = np.geomspace(.05, .8 * far if DS[reg][0] is None else 30, 14); NI = int(sys.argv[3]) if len(sys.argv) > 3 else 6
        fit = lambda t, z: ((t - t.mean()) @ z.T) / ((t - t.mean()) ** 2).sum()
        for n in names(reg):
            f = field(n); z, d = f["z"], f["d"]; c = SkyCoord(f["ra0"], f["de0"], unit="deg").galactic; l, b = np.radians(c.l.deg), np.radians(c.b.deg); mu = d.pmra.values + 1j * d.pmdec.values; tr = cKDTree(np.c_[z.real, z.imag])
            # reflex of the Sun (11, 248, 7) km/s against the halo, along l and b, then turned to east and north
            pl, pb = np.array([-np.sin(l), np.cos(l), 0]), np.array([-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)]); sun = np.array([11., 248., 7.]); e = 1e-4; cc = SkyCoord(c.l.deg, c.b.deg + e, unit="deg", frame="galactic").icrs; c0 = c.icrs; nb_ = (cc.ra.deg - c0.ra.deg) * np.cos(c0.dec.rad) + 1j * (cc.dec.deg - c0.dec.deg); nb_ /= abs(nb_); nl_ = nb_ * -1j      # l grows to the left of b north: east-ish = nb rotated by -90 deg in (east, north)
            for lm in LM:
                for D in DG:
                    for _ in range(NI):
                        i = rg.integers(len(z)); zl = z[rg.integers(len(z))] * 0 + complex(rg.uniform(z.real.min(), z.real.max()), rg.uniform(z.imag.min(), z.imag.max()))
                        if len(tr.query_ball_point([zl.real, zl.imag], 60)) < 1: continue
                        v = rg.normal(0, 155, 3) - sun; ml = (v @ pl * nl_ + v @ pb * nb_) / 4.74 / D; k = np.array(tr.query_ball_point([zl.real, zl.imag], 60)); E = np.maximum(W.G4 * 10 ** lm * (1 / D - 1 / d.D.values[k]), 0)
                        p = W.bend(z[k], mu[k], E, zl, ml, t); m4 = fit(t, p) * 1000; m3 = fit(t[t3], p[:, t3]) * 1000; zn = p.mean(1); dm = m4 - mu[k]; da = (m4 - m3) / 1.5
                        w = np.c_[zn.real, zn.imag]; h = cKDTree(w).query(w, k=2)[0][:, 1] if len(w) > 1 else np.array([9.]); fr = abs(zn - zl) < 15; keep = (h > .6) | ~fr; kk = k[keep]; zz = zn[keep]; r = f["r"][kk] + dm[keep]; a = f["a"][kk] + da[keep]; a2 = f["a2"][kk]
                        best = np.zeros(3); ox, oy = rg.uniform(0, STEP, 2)
                        near = abs(zz - zl) < RAD + 3; zz, r, a, a2, s2 = zz[near], r[near], a[near], a2[near], f["s2"][kk][near]
                        if len(zz) >= 3:
                            for u in np.arange(-1.5, 1.5, STEP):
                                for q in np.arange(-1.5, 1.5, STEP): T, C = W.score(zz, r, s2, a, a2, zl.real + u + ox, zl.imag + q + oy, CAP, False, RMIN); best = np.maximum(best, [T[0], T[1], T.sum()])
                        O.append((n, lm, D, *best, W.halo(c.l.deg, c.b.deg, D), len(zz), np.sqrt(E.max()) / 1000, abs(ml), (np.abs(da[keep][near]) / np.sqrt(np.maximum(a2, 1e-9)) * (a2 > 0)).max() if len(zz) else 0, len(k) - len(kk)))
            print(n, flush=True)
        pd.DataFrame(O, columns="field lm D T1 T2 T12 rho n tE mu best_acc lost".split()).to_parquet(f"{OUT}/res_inject_{reg}.pq")
