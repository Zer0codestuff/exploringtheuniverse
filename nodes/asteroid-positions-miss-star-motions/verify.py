"""Independent check from public data only: are the motions of the reference stars missing in the asteroid positions of ATLAS and other stations?
For a fixed random list of numbered asteroids it downloads all positions (Minor Planet Center API), the predicted places for the same station and time (JPL Horizons)
and the mean star motions on the sky (Gaia archive, DR3), and fits   observed - predicted = constant - k * mu * (t - T0).   k = 1: stars never moved from their catalogue places, k = 0: motions applied.
Shares no code or data with the pipeline of the main result (which used orbits from Gaia DR4). Needs numpy, pandas, requests, scipy, astropy-healpix. About 40 minutes with an empty cache.
Run: python verify.py [--n 40] [--quick]"""
import os, sys, io, re, json, time, warnings
import numpy as np, pandas as pd, requests
from astropy_healpix import HEALPix
import astropy.units as u
warnings.filterwarnings("ignore")
H = os.path.dirname(os.path.abspath(__file__)) + "/"; K = H + "cache/"; os.makedirs(K, exist_ok=True)
A = sys.argv; NAST = int(A[A.index("--n") + 1]) if "--n" in A else 40
def call(fn, f):
    if not os.path.exists(K + fn):
        for i in range(6):
            try: t = f(); break
            except Exception as e: err = e; time.sleep(8 * (i + 1))
        else: raise err
        open(K + fn, "w").write(t); time.sleep(.3)
    return open(K + fn).read()
def ok(r): r.raise_for_status(); return r.text
# ---------- star motions: mean over Gaia DR3 stars of G 15 to 17 in cells of 3.7 degrees, smoothed with the neighbours (field of view of the surveys)
def stars():
    q = """select gaia_healpix_index(4,source_id) as h, count(*) as n, sum(pmra) as a, sum(pmdec) as d from gaiadr3.gaia_source where random_index between 700000000 and 760000000
    and phot_g_mean_mag between 15 and 17 and abs(pmra)<150 and abs(pmdec)<150 group by h"""
    t = pd.read_csv(io.StringIO(call("stars.csv", lambda: ok(requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=900)))))
    n = np.zeros(3072); s = np.zeros((3072, 2)); n[t.h] = t.n; s[t.h, 0] = t.a; s[t.h, 1] = t.d; hp = HEALPix(16, "nested"); nb = hp.neighbours(np.arange(3072)).T; N = n.copy(); S = s.copy()
    for k in range(8): j = nb[:, k]; g = j >= 0; N[g] += .4 * n[j[g]]; S[g] += .4 * s[j[g]]
    return hp, S / N[:, None], int(n.sum())
# ---------- positions
GROUP = {**{s: "ATLAS" for s in ("T05", "T08", "M22", "W68", "R17")}, "G96": "Catalina", "703": "Catalina", "F51": "Pan-STARRS", "F52": "Pan-STARRS", "P07": "P07", "I41": "ZTF"}
LAB = {"V": "Gaia2", "U": "Gaia1", "X": "Gaia3E", "W": "Gaia3", "q": "UCAC4"}; T0 = {"Gaia2": 2015.5, "Gaia1": 2015., "Gaia3E": 2016., "Gaia3": 2016., "UCAC4": 2000.}
def jd(y, m, d): return (pd.Timestamp(y, m, 1) - pd.Timestamp(2000, 1, 1)).days + 2451544.5 + d - 1
def positions(num):
    o = json.loads(call(f"mpc_{num}.json", lambda: ok(requests.get("https://data.minorplanetcenter.net/api/get-obs", json=dict(desigs=[str(num)], output_format=["OBS80"]), timeout=120))))[0]["OBS80"]; R = []
    for l in o.split("\n"):
        if len(l) < 80 or l[77:80] not in GROUP or l[71] not in LAB or l[14] not in "CBcN" or int(l[15:19]) < 2013: continue
        try: R.append((l[77:80], l[71], jd(int(l[15:19]), int(l[20:22]), float(l[23:32])), 15 * (float(l[32:34]) + float(l[35:37]) / 60 + float(l[38:44]) / 3600), (float(l[45:47]) + float(l[48:50]) / 60 + float(l[51:56]) / 3600) * (-1 if l[44] == "-" else 1)))
        except ValueError: continue
    d = pd.DataFrame(R, columns=["st", "c", "jd", "ra", "de"]).drop_duplicates(["st", "jd"]); d["num"] = num; d["lab"] = d.c.map(LAB); d["grp"] = d.st.map(GROUP); return d
def horizons(num, st, t):
    """astrometric places (ICRF, degrees) for the UTC Julian dates t at station st"""
    out = []
    for a in range(0, len(t), 1500):
        b = t[a:a + 1500]; body = "!$$SOF\n" + "\n".join([f"COMMAND='{num};'", "OBJ_DATA='NO'", "MAKE_EPHEM='YES'", "TABLE_TYPE='OBSERVER'", f"CENTER='{st}@399'", "QUANTITIES='1'", "ANG_FORMAT='DEG'", "EXTRA_PREC='YES'", "CSV_FORMAT='YES'", "TIME_TYPE='UT'", "CAL_FORMAT='JD'", "TLIST_TYPE='JD'", "TLIST="] + [f"'{x:.7f}'" for x in b]) + "\n!$$EOF\n"
        def f():
            r = ok(requests.post("https://ssd.jpl.nasa.gov/api/horizons_file.api", data=dict(format="text"), files=dict(input=("q.txt", body)), timeout=300))
            if "$$SOE" not in r: raise RuntimeError(r[-300:])
            return r
        x = call(f"hz_{num}_{st}_{a}.txt", f); x = x[x.index("$$SOE") + 6:x.index("$$EOE")].strip().split("\n"); v = [[float(q) for q in np.array(l.split(","))[[0, 3, 4]]] for l in x]
        if len(v) != len(b): raise RuntimeError(f"{num} {st}: {len(v)} rows for {len(b)} times")
        out += v
    return np.array(out)
def fit(d, T, free=False, comp=("x", "y"), nb=300):
    """k (and the date of zero error with free=True); one constant per station and coordinate; 4 sigma clipping; errors from resampling asteroids"""
    Z = []; 
    for c in comp:
        for _, g in d.groupby("st"): m = -g["mx" if c == "x" else "my"].values; t = g.year.values - T; Z.append(np.c_[g[c].values, m * t if not free else m, m * t, g.num.values, np.full(len(g), len(Z))])
    Z = np.concatenate(Z); r, num, gr = Z[:, 0], Z[:, 3], Z[:, 4].astype(int); B = Z[:, 1:3] if free else Z[:, 1:2]; w = np.ones(len(r)); ids = np.unique(num)
    for _ in range(6):
        W = np.bincount(gr, w); c0 = lambda v: v - (np.bincount(gr, w * v) / W)[gr]; X = np.array([c0(b) for b in B.T]).T; y = c0(r); p = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * y)); e = y - X @ p; s = 1.4826 * np.median(np.abs(e)); w = (np.abs(e) < 4 * s).astype(float)
    i = np.searchsorted(ids, num); k = X.shape[1]; F = np.zeros((len(ids), k, k + 1))
    for a in range(k):
        for b in range(k): F[:, a, b] = np.bincount(i, w * X[:, a] * X[:, b], len(ids))
        F[:, a, k] = np.bincount(i, w * X[:, a] * y, len(ids))
    rg = np.random.default_rng(1); P = np.array([np.linalg.solve(S[:, :k], S[:, k]) for S in (F[rg.integers(0, len(ids), len(ids))].sum(0) for _ in range(nb))])
    if free: z = T - P[:, 0] / P[:, 1]; return p[1], P[:, 1].std(), T - p[0] / p[1], np.diff(np.percentile(z, [16, 84]))[0] / 2
    return p[0], P[:, 0].std()
if __name__ == "__main__":
    t0 = time.time(); hp, M, ns = stars(); print(f"star field from {ns} Gaia DR3 stars, G 15 to 17"); nums = np.sort(np.random.default_rng(20261223).choice(np.arange(200, 30000), NAST, replace=False)); D = []
    for i, n in enumerate(nums):
        d = positions(int(n)); o = []
        for st, g in d.groupby("st"): g = g.sort_values("jd"); z = horizons(int(n), st, g.jd.values); g["x"] = ((g.ra.values - z[:, 1] + 180) % 360 - 180) * np.cos(np.radians(g.de.values)) * 3.6e6; g["y"] = (g.de.values - z[:, 2]) * 3.6e6; o.append(g)
        if o: D.append(pd.concat(o))
        if i % 10 == 9: print(i + 1, "asteroids,", sum(map(len, D)), "positions,", round(time.time() - t0), "s", flush=True)
    d = pd.concat(D, ignore_index=True); d["year"] = 2000 + (d.jd - 2451545) / 365.25; m = M[hp.lonlat_to_healpix(d.ra.values * u.deg, d.de.values * u.deg)]; d["mx"], d["my"] = m[:, 0], m[:, 1]; d = d[(d.x.abs() < 3000) & (d.y.abs() < 3000)]; R = {}
    print("\nstation group and label: share k of the star motion that is missing (1: all, 0: none)")
    for (g, l), q in d.groupby(["grp", "lab"]):
        if len(q) < 300 or q.num.nunique() < 8: continue
        R[g, l] = fit(q, T0[l]); print("%-11s %-7s %6d positions %3d asteroids  mean date %.1f   k = %.2f +- %.2f   RA %.2f +- %.2f   Dec %.2f +- %.2f" % ((g, l, len(q), q.num.nunique(), q.year.mean()) + R[g, l] + fit(q, T0[l], comp=("x",)) + fit(q, T0[l], comp=("y",))))
    a = d[(d.grp == "ATLAS") & (d.lab == "Gaia2")]; f = fit(a, 2015.5, True); print("\nATLAS, date free: growth %.2f +- %.2f of the star motion per year, zero error at %.1f +- %.1f (catalogue epoch 2015.5)" % f)
    print("ATLAS mean offset, observed minus JPL (mas), no fit; in brackets what unmoved stars give:"); a = a.assign(yr=(a.year // 2 * 2).astype(int)); G = []
    for y, q in a.groupby("yr"): px, py = -(q.mx * (q.year - 2015.5)).mean(), -(q.my * (q.year - 2015.5)).mean(); G.append((q.y.median(), py)); print("  %d-%d  RA %+4.0f (%+4.0f)   Dec %+4.0f (%+4.0f)   n %d" % (y, y + 1, q.x.median(), px, q.y.median(), py, len(q)))
    s = lambda q, c: 1.4826 * np.median(np.abs(q - np.median(q))); print("scatter of ATLAS season means in RA (asteroid, station, year with 8 or more positions), before and after the recipe (0.93 of the star motion):")
    for lo, hi in ((2018, 2021), (2021, 2024), (2024, 2027)): q = a[(a.year >= lo) & (a.year < hi)]; g = q.assign(z=q.x + .93 * q.mx * (q.year - 2015.5), yy=q.year.astype(int)).groupby(["num", "st", "yy"]); n = g.x.count() >= 8; print("  %d-%d  %.0f -> %.0f mas (%d seasons)" % (lo, hi, s(g.x.median()[n], 0), s(g.z.median()[n], 0), n.sum()))
    test = [("ATLAS Gaia2 misses the star motions", R["ATLAS", "Gaia2"][0] > .75), ("Catalina Gaia2 does not", abs(R["Catalina", "Gaia2"][0]) < .3), ("Pan-STARRS Gaia3E does not", abs(R["Pan-STARRS", "Gaia3E"][0]) < .3), ("Catalina UCAC4 missed them", R["Catalina", "UCAC4"][0] > .6), ("the ATLAS error is zero near the catalogue epoch", abs(f[2] - 2015.5) < 3), ("the mean Dec offset grows as predicted", all(abs(x - y) < 25 for x, y in G))]; print()
    for n, v in test: print("PASS" if v else "FAIL", n)
    print(round(time.time() - t0), "s"); sys.exit(0 if all(v for _, v in test) else 1)
