"""Repeat the search for past close passes of 1I, 2I and 3I by Gaia DR4 stars. About 10 minutes. Needs numpy, scipy, pandas, numba, requests, astropy.
stars.csv.gz = every DR4 star with a velocity whose straight-line motion passes within 12 pc of one of the three paths in the last 15 Myr (from all 34.9 million usable stars). 40 random rows are checked against the Gaia archive."""
import os, sys, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/lib"); import galorb as O, iso_asym as I
a = pd.read_csv(H + "/stars.csv.gz"); a["plx"] = a.parallax - a.tentative_parallax_bias.fillna(-.03); g = np.random.default_rng(3); G = O.params(); SV = np.array([O.USUN[0], O.VC + O.USUN[1], O.USUN[2]]); TM = 15.
try:
    import gdr4.tap as tp; tp.CACHE = H + "/cache"; os.makedirs(tp.CACHE, exist_ok=True); s = a.sample(40, random_state=1); q = tp.tap_async("select source_id,ra,dec,parallax,pmra,pmdec,radial_velocity from gaiadr4.gaia_source where source_id in (" + ",".join(map(str, s.source_id)) + ")", poll=3, verbose=False).merge(s, on="source_id", suffixes=("", "_t")); print("archive check: %d rows, largest difference in parallax, pmra, pmdec, velocity:" % len(q), [float(abs(q[c] - q[c + "_t"]).max().round(5)) for c in ("parallax", "pmra", "pmdec", "radial_velocity")])
except Exception as e: print("archive check skipped:", repr(e)[:100])
def enc(P, V, off, w):
    p, v = P - off, V - w; tl = -(p * v).sum(1) / (v * v).sum(1) / O.KMS; T = np.where(tl > 0, -.05, -np.clip(np.abs(tl) * 1.25 + .05, .05, TM)); n = np.maximum(120, np.abs(T) / .05); return O._many(np.ascontiguousarray(p), np.ascontiguousarray(v), SV + w, G, T, T / n)
for nm in ("1I", "2I", "3I"):
    x, err = I.vec(nm, 1800); v, u = I.asym(x); w = O.AG @ (-v * u); s = a[(a["m_" + nm] < 12) & (a["t_" + nm] < .05) & (a["t_" + nm] > -TM) & (a.rv_expected_sig_to_noise > 5) & (a.radial_velocity_error < 10)].reset_index(drop=True); e1 = np.cross(w, [0, 0, 1.]); e1 /= np.linalg.norm(e1); e2 = np.cross(w, e1); e2 /= np.linalg.norm(e2); off = [np.zeros(3)]
    while len(off) < 31:
        y = g.uniform(-9, 9, 2)
        if 4 < np.hypot(*y) < 9: off.append(y[0] * e1 + y[1] * e2)
    sd = s[["parallax_error", "pmra_error", "pmdec_error"]].values; C = np.zeros((len(s), 3, 3)); C[:, range(3), range(3)] = 1
    for (i, j), c in zip(((0, 1), (0, 2), (1, 2)), ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr")): C[:, i, j] = C[:, j, i] = s[c].fillna(0)
    L = np.linalg.cholesky(C * sd[:, :, None] * sd[:, None, :] + 1e-12 * np.eye(3)); er = np.maximum(s.radial_velocity_error.values, .2); P0, V0 = O.state(s.ra.values, s.dec.values, s.plx.values, s.pmra.values, s.pmdec.values, s.radial_velocity.values); R = []
    for k, o in enumerate(off):
        m0 = enc(P0, V0, o, w); T = np.zeros(4); T[3] = 99; best = []
        for i in np.where((m0[:, 1] < 4) & (m0[:, 0] > -TM + .1) & (m0[:, 0] < -.001))[0]:
            z = L[i] @ g.standard_normal((3, 200)); p, vv = O.state(s.ra[i], s.dec[i], np.maximum(s.plx[i] + z[0], .1), s.pmra[i] + z[1], s.pmdec[i] + z[2], s.radial_velocity[i] + er[i] * g.standard_normal(200)); m = enc(p, vv, o, w); p1 = (m[:, 1] < 1).mean(); vr = np.median(m[:, 2]); T[:3] += p1 * np.array([1, vr < 15, vr < 8]); T[3] = min(T[3], vr) if p1 > .2 else T[3]; best.append((np.median(m[:, 1]), s.source_id[i], np.median(m[:, 0]), vr))
        R.append(T)
        if k == 0: b = min(best)
    R = np.array(R); print("%s: %.3f km/s from RA %.3f Dec %.3f | expected passes inside 1 pc %.1f, controls %.1f +- %.1f | slower than 15 km/s %.2f, controls %.2f +- %.2f | slowest %.1f km/s, controls %.1f | closest %.2f pc by %d at %.2f Myr, %.1f km/s" % (nm, v, np.degrees(np.arctan2(u[1], u[0])) % 360, np.degrees(np.arcsin(u[2])), R[0, 0], R[1:, 0].mean(), R[1:, 0].std(), R[0, 1], R[1:, 1].mean(), R[1:, 1].std(), R[0, 3], np.median(R[1:, 3]), *b), flush=True)
