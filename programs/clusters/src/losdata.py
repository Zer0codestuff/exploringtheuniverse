"""One velocity per star, perspective corrected, for the line-of-sight test (goal A). Prints counts and calibration only, never a dispersion.
-> data/clusters/ocen/los_<name>.parquet: source_id, r [pc], ph, v (relative to the projected bulk motion), e, src, var, member"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import dmprof as M
from astropy.coordinates import SkyCoord; import astropy.units as U
D = "data/clusters/ocen/"; BH = {"NGC_5139": "ngc5139", "NGC_104": "ngc104", "NGC_6752": "ngc6752"}; EDGE = [10, 13, 17, 22, 28, 35, 43, 52, 62, 75]
def tsv(f, cols, k=0):
    B = [b for b in open(D + f).read().split("#Table")[1:]][k]; L = [l for l in B.split("\n")[1:] if l and l[0] != "#"]; h = L[0].split("\t"); x = pd.DataFrame([l.split("\t") for l in L[3:]], columns=h); return x[cols]
def match(x, s, lim=1.5): i, sep, _ = SkyCoord(x.ra.values * U.deg, x.dec.values * U.deg).match_to_catalog_sky(s); return np.where(sep.arcsec < lim, i, -1)
def calib(a, ea, b, eb):                                                  # robust offset and error scale of a - b
    d = a - b; e = np.hypot(ea, eb); ok = np.abs(d) < 15; m = np.median(d[ok]); z = (d - m) / e; return m, 1.4826 * np.median(np.abs(z)), ok.sum()
for n in sys.argv[1:] or BH:
    q = M.T.loc[n]; g = pd.read_parquet(D + f"gs_{n}.parquet").reset_index(drop=True)
    a0, d0 = np.radians(q.ra), np.radians(q.dec); a, b = np.radians(g.ra.values), np.radians(g.dec.values); KM = M.KM
    tr = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1))
    e, no, r = tr(a0, d0); E, N, R = tr(a, b); V = KM * q.D * (q.pmra * e + q.pmdec * no) + q.rv * r; g["r"] = np.arctan2(np.hypot(R @ e, R @ no), R @ r) * q.D * 1e3; g["ph"] = np.arctan2(R @ e, R @ no); g["vb"] = R @ V
    g["dx"] = (g.pmra - E @ V / KM / q.D) * KM * q.D; g["dy"] = (g.pmdec - N @ V / KM / q.D) * KM * q.D; g["ep"] = KM * q.D * np.hypot(g.pmra_error, g.pmdec_error) / 1.414
    sl = q.sig0 / np.sqrt(1 + g.r / q.rhm); zp = (g.parallax - (1 / q.D - .03)) / np.hypot(g.parallax_error * 1.5, .03); g["member"] = (np.hypot(g.dx, g.dy) < 5 * np.hypot(sl, 2 * g.ep)) & (zp.abs() < 4)
    s = SkyCoord(g.ra.values * U.deg, g.dec.values * U.deg); C = {}
    x = pd.read_csv(D + f"bh_{BH[n]}.txt", sep=r"\s+", skiprows=3, header=None, usecols=[2, 3, 5, 6, 7, 9], names=["ra", "dec", "v", "e", "nrv", "ps"], engine="python") ; C["BH"] = x
    if n == "NGC_5139":
        f = tsv("dc12.tsv", ["RAJ2000", "DEJ2000", "HRV", "e_HRV"]); c = SkyCoord(f.RAJ2000.values, f.DEJ2000.values, unit=(U.hourangle, U.deg)); C["DC12"] = pd.DataFrame(dict(ra=c.ra.deg, dec=c.dec.deg, v=f.HRV.astype(float).values, e=f.e_HRV.astype(float).values))
        f = tsv("so09.tsv", ["RAJ2000", "DEJ2000", "RV", "e_RV"]).astype(float); C["SO09"] = f.set_axis(["ra", "dec", "v", "e"], axis=1); f = tsv("re06.tsv", ["_RA", "_DE", "RV", "e_RV"], 0).apply(pd.to_numeric, errors="coerce").dropna(); C["RE06"] = f.set_axis(["ra", "dec", "v", "e"], axis=1)
    ok4 = g.radial_velocity.notna(); T = pd.DataFrame(dict(DR4=g.radial_velocity.where(ok4))); Er = pd.DataFrame(dict(DR4=g.radial_velocity_error)); g["ps"] = 1.
    for k, x in C.items():
        i = match(x, s); y = x[i >= 0].assign(i=i[i >= 0]).sort_values("e").drop_duplicates("i").set_index("i"); T[k] = y.v; Er[k] = y.e
        if k == "BH": g.loc[y.index, "ps"] = y.ps
        z = T[k].notna() & T.DR4.notna() & g.member; bright = z & (g.radial_velocity_error < 2); m, f, c = calib(T[k][bright], Er[k][bright], T.DR4[bright], Er.DR4[bright]); print(n, k, len(x), "rows, matched", (i >= 0).sum(), "| minus DR4: offset %.2f, error scale %.2f, n %d" % (m, f, c)); m = m if c >= 10 else 0.; T[k] -= m
        print("     PM members:", (T[k].notna() & g.member).sum(), "at r > 10 pc:", (T[k].notna() & g.member & (g.r > 10)).sum(), "of these without DR4 velocity", (T[k].notna() & g.member & (g.r > 10) & ~ok4).sum())
    if n == "NGC_5139":
        for a_, b_ in (("DC12", "BH"), ("SO09", "BH"), ("RE06", "BH"), ("DC12", "SO09")): z = T[a_].notna() & T[b_].notna() & g.member; dd = (T[a_] - T[b_])[z]; print("    ", a_, b_, "n %d offset %.2f scale %.2f, identical %d" % (z.sum(), *calib(T[a_][z], Er[a_][z], T[b_][z], Er[b_][z])[:2], (dd.abs() < .02).sum()))
        m = calib(T.DC12[T.BH.notna()], Er.DC12[T.BH.notna()], T.BH[T.BH.notna()], Er.BH[T.BH.notna()])[0] if (T.DC12.notna() & T.BH.notna() & g.member).sum() >= 10 else 0.; T["DC12"] -= m; print("     DC12 shifted by", round(m, 2))
    fl = {"DR4": .5, "BH": .5, "DC12": .5, "SO09": .5, "RE06": 1.}; Q = pd.DataFrame({k: np.hypot(Er[k] * 1.15, fl[k]) for k in T}).where(T.notna())
    best = Q.fillna(1e9).values.argmin(1); has = T.notna().any(axis=1); g["v"] = T.values[np.arange(len(g)), best] - g.vb; g["e"] = Q.values[np.arange(len(g)), best]; g["src"] = np.array(list(T))[best]
    dv = pd.DataFrame({k: (T[k] - T.values[np.arange(len(g)), best]).abs() / np.hypot(Q[k], g.e) for k in T}).max(axis=1); g["var"] = (dv > 4) | (g.ps < 1e-3); h = g[has & (g.r < 95)].copy(); h.to_parquet(D + f"los_{n}.parquet")
    w = h[h.member & ~h["var"] & (h.v.abs() < 40) & (h.e < 4)]; o = h[h.member & ~h["var"] & h.v.abs().between(40, 100) & (h.e < 4)]; b = [2, 5, 7] + EDGE + [95]
    print("  variable removed:", (h.member & h["var"] & (h.r > 10)).sum(), "\n  r edges", b, "\n  stars in the window ", np.histogram(w.r, b)[0].tolist(), "\n  40 to 100 km/s off  ", np.histogram(o.r, b)[0].tolist(), "\n  median error", [round(w.e[w.r.between(i, j)].median(), 2) for i, j in zip(b[:-1], b[1:])], "\n  sources", w[w.r > 10].src.value_counts().to_dict(), flush=True)
