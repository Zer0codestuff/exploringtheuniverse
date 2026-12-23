"""Colour from the light centre: does the centre of a close pair move along its axis from band to band? NSC DR2 single exposures (nscget.py), Gaia frame corrected with the other objects of the same exposure, refraction fitted from the zenith direction.
usage: colcen.py -> table of targets and controls. Model per object: position = P0 + motion t + offset(band) + D(band) tan z (zenith direction) ; stars of the field give the refraction of an average star (removed with the frame)."""
import sys, os, glob, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
D = "data/lensing/qso/nsc/"; SITE = dict(c4d=(-30.169, -70.804), k4m=(31.963, -111.6), ksb=(31.963, -111.6)); BANDS = ["g", "r", "i", "z", "Y"]
def zenith(ex, mjd, ra, de):
    la, lo = np.array([SITE.get(e[:3], SITE["c4d"]) for e in ex]).T; d = mjd - 51544.5; lst = (280.46061837 + 360.98564736629 * d + lo) % 360; h = np.radians(lst - ra); la, de = np.radians(la), np.radians(de)
    sa = np.sin(la) * np.sin(de) + np.cos(la) * np.cos(de) * np.cos(h); z = np.arccos(sa); x = -np.cos(la) * np.sin(h); y = np.sin(la) * np.cos(de) - np.cos(la) * np.sin(de) * np.cos(h); n = np.sin(z)      # direction to the zenith (E, N)
    return np.tan(z) * x / n, np.tan(z) * y / n
def load(sid, ra, de, sep=1.0):
    m = pd.read_parquet(f"{D}{sid}.parquet"); c = np.cos(np.radians(de)); m = m[(m["flags"] < 4) & (m.magerr_auto < .1)]; t = (m.mjd - 57200) / 365.25
    m["E"] = (m.ra - m.ora) * c * 3.6e6; m["N"] = (m.dec - m.odec) * 3.6e6; m["r"] = np.hypot((m.ora - ra) * c, m.odec - de) * 3600; q = m[m.r < sep].copy(); s = m[(m.r > 3) & (m.class_star > .6) & (m.rmag.between(16, 20.7)) & (m.ndet > 8)]
    O = []
    for e, g in s.groupby("exposure"):
        if len(g) < 5: continue
        w = 1 / (15 ** 2 + (1000 * g.fwhm / 2.35 * g.magerr_auto) ** 2); a, b = np.median(g.E), np.median(g.N); k = (np.abs(g.E - a) < 60) & (np.abs(g.N - b) < 60)
        if k.sum() < 5: continue
        O.append((e, np.average(g.E[k], weights=w[k]), np.average(g.N[k], weights=w[k]), 1.25 * np.std(g.E[k]) / np.sqrt(k.sum()), k.sum()))
    f = pd.DataFrame(O, columns=["exposure", "fE", "fN", "fe", "nf"]); q = q.merge(f, on="exposure")
    if not len(q): return q
    q["x"] = (q.ra - ra) * c * 3.6e6 - q.fE; q["y"] = (q.dec - de) * 3.6e6 - q.fN; q["e"] = np.sqrt(q.fe ** 2 + (1000 * q.fwhm / 2.35 * q.magerr_auto) ** 2 + 5 ** 2); q["tE"], q["tN"] = zenith(q.exposure, q.mjd, ra, de); q["t"] = (q.mjd - 57200) / 365.25; return q.drop_duplicates("exposure")
def fit(q, dcr=True, ref="r"):
    B = [b for b in BANDS if (q["filter"] == b).sum() >= 4]
    if ref not in B or len(B) < 2: return None
    q = q[q["filter"].isin(B)]; n = len(q); Z = np.zeros(n); f = q["filter"].values; cols = [np.r_[np.ones(n), Z], np.r_[Z, np.ones(n)], np.r_[q.t, Z], np.r_[Z, q.t]]; nm = ["x0", "y0", "mx", "my"]
    for b in B:
        k = (f == b) * 1.
        if b != ref: cols += [np.r_[k, Z], np.r_[Z, k]]; nm += ["E" + b, "N" + b]
        if dcr: cols += [np.r_[k * q.tE, k * q.tN]]; nm += ["D" + b]
    A = np.array(cols).T; y = np.r_[q.x, q.y]; e = np.r_[q.e, q.e]; pr = np.array([0 if not s.startswith("D") else 1 / 40. for s in nm]); w = np.ones(2 * n)
    for _ in range(12):
        W = w / e ** 2; C = np.linalg.pinv(A.T @ (A * W[:, None]) + np.diag(pr ** 2)); p = C @ (A.T @ (W * y)); r = (y - A @ p) / e; s = max(1, 1.48 * np.median(np.abs(r))); w = 1 / np.maximum(1, np.abs(r / s) / 2.)
    return dict(p=dict(zip(nm, p)), C=C * s ** 2, nm=nm, s=s, n=n, B=B, cnt={b: int((f == b).sum()) for b in B})
def along(F, pa, u):      # offset u - r along and across the axis
    a, b = np.sin(np.radians(pa)), np.cos(np.radians(pa)); i, j = F["nm"].index("E" + u), F["nm"].index("N" + u); v = np.zeros(len(F["nm"])); v[i], v[j] = a, b; c = np.zeros(len(v)); c[i], c[j] = b, -a; P = np.array([F["p"][k] for k in F["nm"]]); return v @ P, np.sqrt(v @ F["C"] @ v), c @ P, np.sqrt(c @ F["C"] @ c)
if __name__ == "__main__":
    six = pd.read_csv("data/lensing/qso/six.csv"); sc = pd.read_pickle("data/lensing/qso/scene.pkl").set_index("source_id"); L = [(r.source_id, r.name, r.ra, r.dec, sc.pa.get(r.source_id, 0.), "T") for r in six.itertuples(index=False)]; c = pd.read_csv("data/lensing/qso/ctrl.csv"); pa = {r.source_id: sc.pa.get(r.source_id, 0.) for r in six.itertuples()}; L += [(r.source_id, r.name, r.ra, r.dec, pa[r.of], "c") for r in c.itertuples(index=False)]; O = []
    for s, n, ra, de, p, k in L:
        if not os.path.exists(f"{D}{s}.parquet"): continue
        q = load(s, ra, de); F = fit(q) if len(q) > 12 else None
        if F is None: print(n, "too few"); continue
        for u in F["B"]:
            if u != "r": a = along(F, p, u); O.append((k, n, u, F["cnt"][u], F["cnt"]["r"], *a, F["s"], F["p"].get("D" + u, np.nan) - F["p"].get("Dr", np.nan)))
    o = pd.DataFrame(O, columns=["k", "name", "band", "n", "nr", "along", "ea", "across", "ec", "scale", "dD"]); o.to_csv("data/lensing/qso/colcen.csv", index=False); print(o[o.k == "T"].round(1).to_string()); x = o[o.k == "c"]
    for u, g in x.groupby("band"): print("controls", u, len(g), "median along %.1f across %.1f; scatter %.1f %.1f; median error %.1f; chi %.2f %.2f" % (g.along.median(), g.across.median(), 1.48 * np.median(np.abs(g.along - g.along.median())), 1.48 * np.median(np.abs(g.across - g.across.median())), g.ea.median(), np.std(g.along / g.ea), np.std(g.across / g.ec)))
