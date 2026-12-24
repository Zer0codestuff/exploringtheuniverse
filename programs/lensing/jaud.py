"""Audit of nodes/jupiter-saturn-bend-starlight with own code. Step 1: residuals of all visits within 1.05 deg of Jupiter or Saturn, from the shared all-sky store.
Planet: JPL Horizons vectors (body centres 599, 699, barycentric, ICRF, TDB, 3 h), light time solved here, seen from Gaia's own place. Star parameters: five, from the visits farther than 1.05 deg from both planets.
python jaud.py eph | ex <part 0..2>"""
import sys, os, glob, io; sys.path[:0] = ["programs/allsky", "."]; import numpy as np, pandas as pd, requests, ephem, store; from scipy.interpolate import CubicSpline; from scipy.spatial import cKDTree
OUT = "data/lensing/jup"; CAU = 173.1446326846693; AS = 206264.80624709636; LB = 1.550519768e-8
def tdb(tcb): return 2455197.5 + tcb / 86400 - LB * ((2455197.5 - 2443144.5003725) + tcb / 86400) - 6.55e-5 / 86400      # JD in TDB from seconds of TCB since J2010.0
def eph():
    for n, k in (("jup", 599), ("sat", 699)):
        L = []
        for a, b in (("2014-07-01", "2016-06-01"), ("2016-06-01", "2018-05-01"), ("2018-05-01", "2020-03-01")):
            t = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=dict(format="text", COMMAND=f"'{k}'", OBJ_DATA="NO", MAKE_EPHEM="YES", EPHEM_TYPE="VECTORS", CENTER="'500@0'", START_TIME=f"'{a}'", STOP_TIME=f"'{b}'", STEP_SIZE="'3h'", OUT_UNITS="AU-D", REF_SYSTEM="ICRF", REF_PLANE="FRAME", VEC_TABLE="1", CSV_FORMAT="YES", TIME_TYPE="TDB"), timeout=200).text
            L += [[float(v) for i, v in enumerate(r.split(",")) if i in (0, 2, 3, 4)] for r in t[t.index("$$SOE") + 5:t.index("$$EOE")].strip().splitlines()]
        x = np.array(L); x = x[np.unique(x[:, 0], return_index=True)[1]]; np.save(f"{OUT}/{n}.npy", x); print(n, len(x), x[0])
class Planet:
    def __init__(s, n): x = np.load(f"{OUT}/{n}.npy"); s.f = CubicSpline(x[:, 0], x[:, 1:])
    def see(s, tcb, late=0.):
        """vector Gaia to planet (au) at the planet time t - light time (late = 0) or t (late = 1); tcb in s since J2010.0 at Gaia"""
        t = tdb(tcb); g = ephem.pos(tcb); lt = 0.
        for _ in range(4): d = s.f(t - lt) - g; lt = np.sqrt((d ** 2).sum(-1)) / CAU
        return d if not late else s.f(t - lt * (1 - late)) - g
if __name__ == "__main__":
    if sys.argv[1] == "eph": eph(); sys.exit()
    part = int(sys.argv[2]); P = [Planet("jup"), Planet("sat")]; tg = np.arange(ephem.TREF - 2.95 * ephem.YR, ephem.TREF + 2.6 * ephem.YR, 3 * 3600.); path = np.concatenate([(lambda d: d / np.sqrt((d ** 2).sum(-1))[:, None])(p.see(tg)) for p in P]); tree = cKDTree(path); R = []; NEAR = np.radians(1.05); ns = 0
    fs = store.names()[part::3]; import pyarrow.parquet as pq
    for c, n in enumerate(fs):
        src = pq.read_table(f"{store.OUT}/src/{n}.parquet"); ra, de = src["ra0"].to_numpy(), src["dec0"].to_numpy(); _, _, u = ephem.triad(ra, de)
        if tree.query(u[::max(1, len(u) // 300)], distance_upper_bound=.12)[0].min() == np.inf: continue
        hit = np.isfinite(tree.query(u, distance_upper_bound=.0205)[0])
        if not hit.any(): continue
        d = store.decode(pq.read_table(f"{store.OUT}/tr/{n}.parquet", use_threads=False), src); o = d["o"]; S = src.to_pandas()
        for i in np.where(hit)[0]:
            s = slice(o[i], o[i + 1]); t = d["t"][s]
            if len(t) < 12: continue
            e, no, r = ephem.triad(ra[i], de[i]); tb = t * ephem.YR + ephem.TREF; tc = tb - (ephem.pos(tb) @ r) * 499.004784; near = np.zeros(len(t), int); Z = []
            for k, p in enumerate(P):
                v = p.see(tc); v /= np.sqrt((v ** 2).sum(-1))[:, None]; near[(v @ r > np.cos(NEAR))] = k + 1
            m = near == 0
            if near.max() == 0 or m.sum() < 9: continue
            sn, cs, w = np.sin(d["th"][s]), np.cos(d["th"][s]), d["w"][s]; A = np.c_[sn, cs, sn * t, cs * t, d["fw"][s]]; sg = np.hypot(d["s"][s], .05); ok = m.copy(); ex = 0.
            for it in range(6):
                W = 1 / (sg[ok] ** 2 + ex ** 2); C = np.linalg.pinv((A[ok] * W[:, None]).T @ A[ok]); b = C @ (A[ok].T @ (W * w[ok])); y = w - A @ b; q = 1.4826 * np.median(abs(y[ok])); z = (y[ok] ** 2 * W).sum() / max(ok.sum() - 5, 1)
                if z > 1.1: ex = np.sqrt(ex ** 2 + (z - 1) * np.median(sg[ok]) ** 2 * .7)
                ok = m & (abs(y) < 4.5 * np.sqrt(sg ** 2 + ex ** 2))
                if ok.sum() < 9: break
            if ok.sum() < 9: continue
            chi0 = (y[ok] ** 2 / sg[ok] ** 2).sum() / max(ok.sum() - 5, 1); ns += 1
            for j in np.where(near > 0)[0]:
                p = P[near[j] - 1]; v = p.see(tc[j]); vi = p.see(tc[j], 1.); D = np.sqrt(v @ v); g = lambda v: np.array([(v @ e), (v @ no)]) / (v @ r) * AS      # planet on the star's tangent plane, arcsec
                a = g(v); a1 = g(vi); R.append((S.source_id.iloc[i], near[j], tc[j], d["q"][s][j], w[j] * 0 + y[j], d["s"][s][j], d["x"][s][j], ex, np.sqrt(A[j] @ C @ A[j]), chi0, -(sn[j] * a[0] + cs[j] * a[1]), cs[j] * a[0] - sn[j] * a[1], a1[0] - a[0], a1[1] - a[1], sn[j], cs[j], D, S.g.iloc[i], S.nueff.iloc[i]))
        if c % 400 == 0: print(c, len(fs), ns, len(R), flush=True)
    pd.DataFrame(R, columns="sid planet tc q y s x ex sfit chi0 al ac dE dN sn cs D g nueff".split()).to_parquet(f"{OUT}/near{part}.parquet"); print("done", ns, len(R))
