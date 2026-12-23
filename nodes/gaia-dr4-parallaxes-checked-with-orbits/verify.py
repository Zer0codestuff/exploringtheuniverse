"""Re-derive the numbers of this node. Needs numpy, pandas, pyarrow, requests, datafusion.
 default (about 10 minutes): all numbers from the table; then every combined orbit of Gaia DR4 is downloaded again and the result repeated with the fresh values; then G and the DR4 correction of 400 stars from the main table.  --quick: table only."""
import os, sys, re, io, struct, time, numpy as np, pandas as pd, requests; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import zplib as L; from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; _c = None
def report(t, n):
    g = t[t.kind == "giant"]; [print("%s giants, %s: n %d, zero point %.1f +- %.1f microarcsec, scale %.4f +- %.4f, light factor %.2f" % (n, "after the DR4 correction" if k else "as listed", len(g), 1000 * c[1], 1000 * e[1], np.exp(c[0]), e[0], c[2]), flush=True) for k in (False, True) for c, e in [(L.solve(g, k), L.boot(g, k))]]; return g
def one(a):
    global _c
    f, w, cols = a
    for k in range(6):
        try:
            if _c is None:
                from datafusion import SessionContext, SessionConfig; from datafusion.object_store import Http
                _c = SessionContext(SessionConfig().set("datafusion.execution.parquet.pushdown_filters", "true").set("datafusion.execution.parquet.enable_page_index", "true").set("datafusion.execution.target_partitions", "1")); _c.register_object_store("https://", Http("https://cdn.gea.esac.esa.int"), "cdn.gea.esac.esa.int")
            n = "t%d" % time.time_ns(); _c.register_parquet(n, HOST + f); d = _c.sql(f"select {cols} from {n} where {w}").to_pandas(); _c.deregister_table(n); return d
        except Exception as x: err = str(x)[:200]; time.sleep(1.5 * 2 ** k)
    raise IOError(f + " " + err)
def files(p): return re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(HOST + p + "_data_file_sizes.txt", timeout=60).text)
def span(a):                                                                 # first and last source of a file, from its footer
    import pyarrow.parquet as pq; p, f, n = a; n = int(n)
    for k in range(6):
        try:
            b = requests.get(HOST + p + f, headers={"Range": f"bytes={max(n-262144,0)}-{n-1}"}, timeout=60).content; q = struct.unpack("<I", b[-8:-4])[0] + 8
            if q > len(b): b = requests.get(HOST + p + f, headers={"Range": f"bytes={n-q}-{n-1}"}, timeout=60).content
            m = pq.read_metadata(io.BytesIO(b)); j = m.schema.names.index("source_id"); s = [m.row_group(i).column(j).statistics for i in range(m.num_row_groups)]; return p + f, min(x.min for x in s), max(x.max for x in s)
        except Exception as x: err = x; time.sleep(1.5 ** k)
    raise IOError(f + repr(err))
if __name__ == "__main__":
    t = L.prep(pd.read_csv(H + "/stars.csv.gz")); NP = int(os.environ.get("NPROC", 3)); g = report(t, "1. table,")
    print("2. medians without a model (scale 1): Gaia parallax minus orbit parallax, as listed / after the correction"); B = [.3, .4, .5, .6, .8, 1, 1.5, 2.5, 5]
    for a, b in zip(B[:-1], B[1:]): q = g[g.parallax.between(a, b)]; u, v = L.median(q), L.median(q, True); print("   parallax %.1f to %.1f mas: %.1f +- %.1f / %.1f +- %.1f" % (a, b, u[1], u[2], v[1], v[2]))
    print("3. left over after the correction, scale 1"); yr = g.period / 365.25
    for n, x, b in (("colour", g.nueff, [1.2, 1.34, 1.38, 1.42, 1.46, 1.48, 1.5]), ("G", g.G, [4, 8, 9, 10, 11, 12, 13, 14]), ("period in years", yr, [0, .8, 2, 3, 5]), ("ecliptic latitude", g.ecl_lat, [-90, -45, 0, 45, 90])): print("   %s: " % n + "; ".join("%g to %g: %+.1f +- %.1f" % (p, q, *L.mean(g[x.between(p, q)])) for p, q in zip(b[:-1], b[1:])))
    for n, k in (("G < 11 and colour 1.42 to 1.50 (like Cepheids), scale free", (g.G < 11) & (g.nueff > 1.42)), ("period above 3 years, scale free", yr > 3), ("period below 0.8 years, scale free", yr < .8)): print("   %s: n %d, %+.1f +- %.1f" % (n, k.sum(), 1000 * L.solve(g[k], True)[1], 1000 * L.boot(g[k], True)[1]))
    k = t[t.kind == "dark"]; x = k.r - np.log(1 + .0542 / k.parallax); w = 1 / (k.rel ** 2 + .012 ** 2); print("4. %d dwarfs with a companion too heavy for any pair of normal stars: size ratio against the giants %+.4f +- %.4f" % (len(k), (w * x).sum() / w.sum(), w.sum() ** -.5))
    r = np.random.default_rng(1); s = g.copy(); o = []
    for z in (0., -.06):
        for _ in range(6):
            f = lambda c: s[c] + s[c + "_error"] * r.normal(size=len(s)); m = s.copy()
            for c in ("semi_major_axis", "semi_amplitude_primary", "inclination"): m[c] = f(c)
            m["r"] = L.prep(m).r - g.r + np.log(1 - z / g.parallax) - .9 * g.companion_light; o.append((z, 1000 * L.solve(m)[1]))
    print("5. artificial data with a zero point of 0 and -60: fitted %.1f and %.1f" % tuple(np.mean([v for z, v in o if z == q]) for q in (0., -.06)))
    CB = [1.2, 1.34, 1.38, 1.42, 1.46, 1.48, 1.5]; f = lambda c: g[c] + g[c + "_error"] * r.normal(size=len(g)); o = []             # noise in every measured number, the parallax included; weights and the 8 percent cut computed again from the noisy values; nothing depends on period
    for _ in range(10):
        m = g.copy(); a, i, w = g.semi_major_axis, np.radians(g.inclination), r.uniform(0, 2 * np.pi, len(g)); N = lambda x: x + g.semi_major_axis_error * r.normal(size=len(g)); A, B, F, D = N(a * np.cos(w)), N(a * np.sin(w) * np.cos(i)), N(-a * np.sin(w)), N(a * np.cos(w) * np.cos(i)); u, v = (A * A + B * B + F * F + D * D) / 2, A * D - B * F; m["semi_major_axis"] = np.sqrt(u + np.sqrt(np.maximum(u * u - v * v, 0))); m["inclination"] = np.degrees(np.arccos(np.clip(v / m.semi_major_axis ** 2, -1, 1)))
        for c in ("semi_amplitude_primary", "eccentricity"): m[c] = np.hypot(f(c), g[c + "_error"] * r.normal(size=len(g))).clip(0, .95 if c == "eccentricity" else None)
        m["parallax"] = f("parallax"); m = L.prep(m); t0 = g.parallax - g.tentative_parallax_bias - .004; m["r"] = m.r - g.r + np.log(t0 / g.parallax) - .9 * g.companion_light; m = m[m.rel < .08]; y = m.period / 365.25; o.append([1000 * L.solve(m[k], True)[1] for k in (y > 0, y < .8, y > 3)] + [L.mean(m[k])[0] for k in (y < .8, y > 3)] + [L.mean(m[m.nueff.between(p, q)])[0] for p, q in zip(CB[:-1], CB[1:])] + [L.mean(m[(m.G < 11) & (m.nueff > 1.42)])[0]])
    z = np.mean(o, 0); d = [1000 * L.solve(g[k], True)[1] for k in (yr > 0, yr < .8, yr > 3)] + [L.mean(g[k])[0] for k in (yr < .8, yr > 3)]
    print("6. artificial data with noise in all values and a leftover of 4.0 at every period, against the real data: all periods %.1f (real %.1f); scale free, below 0.8 years %.1f (%.1f), above 3 years %.1f (%.1f); scale 1, below 0.8 years %.1f (%.1f), above 3 years %.1f (%.1f)" % tuple(x for q in zip(z[:5], d) for x in q), flush=True)
    print("   colour ranges as in 3, real minus artificial plus 4.0: " + ", ".join("%+.1f" % (L.mean(g[g.nueff.between(p, q)])[0] - x + 4) for p, q, x in zip(CB[:-1], CB[1:], z[5:11]))); q = g[(g.G < 11) & (g.nueff > 1.42)]; print("   like Cepheids, scale 1: %+.1f +- %.1f, artificial %.1f" % (*L.mean(q), z[11]), flush=True)
    if "--quick" in sys.argv: raise SystemExit
    P = "Non-single_stars/NssTwoBodyOrbit/"; C = "source_id, parallax, parallax_error, period, eccentricity, eccentricity_error, inclination, inclination_error, semi_major_axis, semi_major_axis_error, semi_amplitude_primary, semi_amplitude_primary_error"
    with ProcessPoolExecutor(NP) as ex: d = pd.concat([x for x in ex.map(one, [(P + f, "solution_type = 'AstroSpectroSB1'", C) for f, _ in files(P)]) if len(x)])
    print("7. orbits with astrometry and velocities downloaded: %d; stars of the table among them %d of %d" % (len(d), t.source_id.isin(d.source_id).sum(), len(t)), flush=True); n = t[["source_id", "kind", "G", "nueff", "tentative_parallax_bias", "companion_light"]].merge(d, on="source_id"); report(L.prep(n), "   fresh values,")
    q = t.sample(400, random_state=4); p = "GaiaSource/"
    with ThreadPoolExecutor(16) as ex: S = list(ex.map(span, [(p, *x) for x in files(p)]))
    J = [(f, "source_id in (" + ",".join(map(str, i)) + ")", "source_id, phot_g_mean_mag, tentative_parallax_bias") for f, a, b in S for i in [q.source_id[q.source_id.between(a, b)].tolist()] if i]
    with ProcessPoolExecutor(NP) as ex: m = pd.concat([x for x in ex.map(one, J) if len(x)]).merge(q, on="source_id")
    print("8. main table, %d stars: largest difference in the correction %.6f mas, in G %.3f mag" % (len(m), (m.tentative_parallax_bias_x - m.tentative_parallax_bias_y).abs().max(), (m.phot_g_mean_mag - m.G).abs().max()))
