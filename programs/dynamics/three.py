"""The three heavy dark candidates of the repaired census: velocities, Hipparcos/Tycho-2, joint fits, residual images. three.py get | joint | inj"""
import sys, io, requests, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import joint as J, joint_run as JR, mlr; from gdr4 import epochs as E
D = "data/dynamics/vol/"; S = {4077255953522605824: .92, 5219699838168437504: 1.25, 5267151117889973504: .60}
def viz(c, a, d, r=20): t = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": c, "-c": f"{a} {d}", "-c.rs": r, "-out.max": 3, "-out.all": 1}, timeout=60).text; L = [l for l in t.split("\n") if l.strip() and l[0] != "#"]; return [dict(zip([x.strip() for x in L[0].split("\t")], [x.strip() for x in l.split("\t")])) for l in L[3:]]
if __name__ == "__main__":
    f = pd.read_parquet(D + "nssall.parquet").set_index("source_id")
    if sys.argv[1] == "get":
        rv = E.fetch(list(S), "EPOCH_PARAMETERS_RVS_SINGLE"); pd.to_pickle(rv, D + "three_rv.pkl")
        for s in S:
            q = f.loc[s]; print("==", s, dict(ra=round(q.ra, 5), dec=round(q.dec, 5), G=round(q.G, 2), bp_rp=round(q.bp_rp, 3), MG=round(q.MG, 2)), "RV:", None if s not in rv or rv[s] is None or not len(rv[s]) else [np.round(x, 2).tolist() for x in J.rvget(rv[s])])
            for n, c, k in (("Tycho-2", "I/259/tyc2", ("TYC1", "TYC2", "RAdeg", "DEdeg", "EpRA-1990", "EpDE-1990", "e_RAdeg", "e_DEdeg", "pmRA", "pmDE", "e_pmRA", "HIP", "BTmag", "VTmag")), ("HIP2", "I/311/hip2", ("HIP", "RArad", "DErad", "e_RArad", "e_DErad", "pmRA", "pmDE", "Plx")), ("RAVE", "III/283/ravedr6", None), ("GALAH", "J/MNRAS/506/150/stars", None), ("UCAC5", "I/340/ucac5", None), ("APOGEE", "III/286/allstars", None), ("LAMOST", "V/156/dr7lrs", None), ("DR3", "I/355/gaiadr3", ("Source", "RV", "e_RV", "Teff", "logg", "[Fe/H]", "RUWE", "pmRA", "pmDE", "Plx"))):
                try:
                    for r in viz(c, q.ra, q.dec, 6): print("  ", n, {x: v for x, v in r.items() if v and (k is None or x in k)} if k or len(r) < 40 else {x: v for x, v in list(r.items())[:26] if v})
                except Exception as e: print("  ", n, repr(e)[:60])
    if sys.argv[1] == "joint":
        from concurrent.futures import ProcessPoolExecutor
        rv = pd.read_pickle(D + "three_rv.pkl"); k = np.pi / 180
        G = {4077255953522605824: [(275.9426678, -24.6167300, 5.4, -9.2, 1999.508, 1.3)], 5219699838168437504: [(126.0659178, -74.8782211, -49.1, 32.3, 1998.169, 1.0)], 5267151117889973504: [(110.3817900, -70.8823814, 34.9, 101.9, 1998.216, 1.2)]}     # UCAC5: Gaia DR1 position (2015.0) and motion back to the UCAC epoch
        def hist(s, tyc=True):
            z = pd.read_parquet(f"{J.C.RAW}/{s}.parquet", columns=["ra0", "dec0"]).iloc[0]; H = []; cd = np.cos(z.dec0 * k)
            for a, d, pa, pd_, ep, e in G[s]: T = ep - 2017.5; H += [[0, T, 0, (a - z.ra0) * cd * 3.6e6 + pa * (ep - 2015), np.hypot(e * (2015 - ep), 10)], [0, T, 1, (d - z.dec0) * 3.6e6 + pd_ * (ep - 2015), np.hypot(e * (2015 - ep), 10)]]
            if tyc and s == 5219699838168437504: r = [x for x in viz("I/259/tyc2", f.ra[s], f.dec[s], 6) if x.get("TYC1") == "9206"][0]; H += [[0, 1.73 - 27.5, 0, (float(r["RA(ICRS)"]) - z.ra0) * cd * 3.6e6, 35.], [0, 1.76 - 27.5, 1, (float(r["DE(ICRS)"]) - z.dec0) * 3.6e6, 35.]]
            return np.array(H)
        for s in ([int(x) for x in sys.argv[2:]] or S):
            v = J.rvget(rv[s])
            for nm, w, H in (("astrometry only", tuple(np.empty(0) for _ in range(3)), J.NOH), ("+ velocities", v, J.NOH), ("+ velocities + old positions", v, hist(s))):
                o, h = J.fit(s, f.parallax[s], S[s], w, H_=H, nstart=10, ns=3000); np.save(D + f"three_{s}_{nm.count('+')}.npy", h); m = np.array([J.m2dark(x, S[s]) for x in (h[:, 3] / h[:, 11] / np.exp(h[:, 0])**(2 / 3))[::7]])
                print(s, nm, "| P %.2f (%.2f-%.2f) e %.3f (%.3f-%.3f) K %.1f (%.1f-%.1f) A %.3f f %.2f (%.2f-%.2f) dlnL dark %.1f | plx %.3f inc %.0f | M2 dark %.2f (%.2f-%.2f), light free %.2f (%.2f-%.2f)" % (*[o[x] for x in ("P", "P_lo", "P_hi", "e", "e_lo", "e_hi", "K", "K_lo", "K_hi", "A", "f", "f_lo", "f_hi", "dlnl_dark", "plx", "inc")], *np.percentile(m, [50, 2.5, 97.5]), o["m2"], o["m2_lo"], o["m2_hi"]), flush=True)
    if sys.argv[1] == "inj":
        """ordinary and heavy companions on the scans of these three stars, P 8 to 20 yr, e 0 to 0.9 flat, same fit as the census (astrometry only)"""
        import bhwide as B, bhmock as K; from bhwide import C, fit; from tiorb import m2dark
        g = np.random.default_rng(8); fits = pd.read_parquet(D + "fit200d.parquet").set_index("source_id"); R = []
        for s, M1 in S.items():
            b = C.load(s); t, sn, cs = b.t.values, np.sin(b.th.values), np.cos(b.th.values); X = fit.design(b, 1); jit = max(float(fits.jit[s]), .01); plx = f.parallax[s]
            for M2 in (.6, 1., 1.4):
                for i in range(int(sys.argv[2])):
                    P, e = np.exp(g.uniform(np.log(8), np.log(20))), g.uniform(0, .9); m = M1 + M2; a = P**(2 / 3) * M2 / m**(2 / 3); o = dict(P0=P, e0=e, a0=a, ph0=g.uniform(0, 2 * np.pi), ci=g.uniform(-1, 1), om=g.uniform(0, 2 * np.pi), Om=g.uniform(0, 2 * np.pi)); sg = np.hypot(b.s.values, jit)
                    w = K.signal(o, t, sn, cs, plx) + plx * X[:, 2] + sg * g.standard_normal(len(t)); r = B.prof(t, sn, cs, w, b.s.values, X, fits.G[s], plx); R.append(dict(star=s, M2=M2, P0=P, e0=e, P=r["P"], e=r["e"], A=r["A"], Amin=r["Amin"], m2=m2dark(r["A"], M1), ok=r["Amin"] / r["A"] > .8))
            pd.DataFrame(R).to_parquet(D + "three_inj.parquet")
        q = pd.DataFrame(R); q["eb"] = pd.cut(q.e0, [0, .3, .6, .75, .9]); q["fake"] = (q.m2 > 1.3) & (q.e > .8); print(q.groupby(["star", "M2", "eb"], observed=True).agg(n=("m2", "size"), ok=("ok", "mean"), m2=("m2", "median"), lo=("m2", lambda x: x.quantile(.16)), hi=("m2", lambda x: x.quantile(.84)), de=("e", "median"), fake=("fake", "mean")).round(2).to_string())
        k = q[q.ok]; print("after the cut A_min/A > 0.8: ", k.groupby(["star", "M2"]).agg(n=("m2", "size"), m2=("m2", "median"), lo=("m2", lambda x: x.quantile(.025)), hi=("m2", lambda x: x.quantile(.975)), fake=("fake", "mean")).round(2).to_string())
