"""Re-derive the numbers of this node. Needs numpy, pandas, scipy, pyarrow, requests, datafusion (matplotlib for --figure).
1 to 4: fit and artificial clusters from the shipped tables. 5: positions and proper motions of all stars are downloaded again from the Gaia DR4 main table (bulk files) and the fit is repeated with them.  --quick: without 5."""
import os, sys, re, io, struct, time, numpy as np, pandas as pd, requests; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import stack as T; from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; _c = None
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
def triad(ra, de): a, b = np.radians(ra), np.radians(de); return np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1)
def from_gaia(d, c):
    """velocity of each star in its cluster (km/s) along and across the cluster motion, place in units of a, from positions and proper motions"""
    x = d.merge(c.reset_index(), on="cluster", suffixes=("", "_c")); E, N, _ = triad(x.ra.values, x.dec.values); e, n, r = triad(x.ra_c.values, x.dec_c.values); V = T.K / x.parallax.values[:, None] * (x.pmra_c.values[:, None] * e + x.pmdec_c.values[:, None] * n) + x.rv.values[:, None] * r; k = x.parallax.values / T.K; s = T.K * x.distance.values / 1000
    vx, vy = s * (x.pmra - (E * V).sum(1) * k), s * (x.pmdec - (N * V).sum(1) * k); b = np.hypot(x.pmra_c, x.pmdec_c); bx, by = x.pmra_c / b, x.pmdec_c / b; pc = np.radians(1) * x.distance; X, Y = (x.ra - x.ra_c) * np.cos(np.radians(x.dec)) * pc - x.x0, (x.dec - x.dec_c) * pc - x.y0
    return pd.DataFrame(dict(cluster=x.cluster, source_id=x.source_id, star_mass=x.star_mass, R=np.hypot(X, Y) / x.a, angle=np.arctan2(Y, X), v1=vx * bx + vy * by, v2=-vx * by + vy * bx, e=np.hypot(s * np.hypot(x.pmra_error, x.pmdec_error) / 2 ** .5, .02), G=x.G))
def full(s, c): return s.merge(c[["a", "mass", "depth_shift", "centre_error"]], left_on="cluster", right_index=True).sort_values("cluster", kind="stable").reset_index(drop=True)
def report(n, s):
    o = T.fit(s); l = np.array([x[0] for x in o]); l -= l[0]; print(f"{n}: {s.cluster.nunique()} clusters, {len(s)} stars, {(s.R < .25).sum()} inside a quarter of the half-number radius; best dark fraction {T.FG[l.argmax()]:g}; log likelihood against no dark mass: " + ", ".join(f"{f:g}: {x:+.1f}" for f, x in zip(T.FG[1:7], l[1:7])), flush=True); return o, l
def main():
    c = pd.read_csv(H + "/clusters.csv", index_col="cluster"); raw = pd.read_csv(H + "/stars.csv.gz"); s, D = T.centre_velocity(full(raw, c), True); n = s.groupby("cluster").cluster.transform("size"); small = n <= s.groupby("cluster").size().median(); J = {}
    for k, (nm, t, F, NS) in enumerate((("1. all clusters", s, ((0, None), (0, .05), (0, .15), (.01, .05), (.02, .05), (.03, .05), (.04, None)), 6), ("2. half with few stars", s[small].reset_index(drop=True), ((0, None), (0, .05), (.04, .05), (.1, .05), (.07, None)), 6), ("3. half with many stars", s[~small].reset_index(drop=True), ((0, .05), (0, .15), (.03, None)), 4))):
        o, l = report(nm, t); J[nm] = dict(data=l); print("   catalogue mass, median %.0f; shares of the wide parts by radius %s" % (c.mass[t.cluster.unique()].median(), np.round(o[0][1], 2)))
        for f, z in F: P = T.profile(t, z); L = np.array([(lambda y: y - y[0])(np.array([x[0] for x in T.fit(T.artificial(t, f, o[0], 100 * j + int(1000 * f), P, D))])) for j in range(NS)]); J[nm][f, z] = L; print(f"   artificial, {'mass like star counts' if z is None else f'mass like visible stars, {100*z:.0f}% white dwarfs'}, dark {f:g}: log likelihood at 0.02 {np.sort(L[:, 3]).round(1)} (data {l[3]:.1f}), at 0.04 {np.sort(L[:, 4]).round(1)} (data {l[4]:.1f}), at 0.07 {np.sort(L[:, 5]).round(1)} (data {l[5]:.1f})", flush=True)
    t = s[small].reset_index(drop=True); o = T.fit(t); P = T.profile(t, .05); u = T.groups(t)
    for x in (.25, .5):
        L = []
        for j in range(8): h = (np.random.default_rng(j).random(u.max() + 1) < x)[u]; m0, m1 = (T.artificial(t, f, o[0], 900 + j, P, D) for f in (0, .1)); m0.loc[h, ["v1", "v2"]] = m1.loc[h, ["v1", "v2"]]; y = np.array([z[0] for z in T.fit(m0)]); L.append(y - y[0])
        L = np.array(L); print(f"   2b. small clusters, a share {x:g} of them with dark 0.1, the rest none: log likelihood at 0.04 {np.sort(L[:, 4]).round(1)} (data {J['2. half with few stars']['data'][4]:.1f}), at 0.07 {np.sort(L[:, 5]).round(1)} (data {J['2. half with few stars']['data'][5]:.1f})", flush=True)
    for nm in ("NGC_3532", "NGC_2516", "NGC_6475"): t = s[s.cluster == c.index[c.name == nm][0]]; print("4. %s, middle speed in one direction (km/s): " % nm + ", ".join("R %g to %g: %.2f +- %.2f" % (a, b, m, 1.17 * m / len(v) ** .5) for a, b in ((0, .12), (.12, .25), (.25, .45), (.45, .8), (.8, 1.4)) for q in [t[t.R.between(a, b) & (np.hypot(t.v1, t.v2) < 3)]] for v in [np.r_[q.v1, q.v2]] for m in [1.4826 * np.median(abs(v))]))
    if "--figure" in sys.argv: figure(s, c, J, D)
    if "--quick" in sys.argv: return
    p = "GaiaSource/"; NP = int(os.environ.get("NPROC", 3))
    with ThreadPoolExecutor(16) as ex: S = list(ex.map(span, [(p, *x) for x in files(p)]))
    ids = np.unique(raw.source_id.values); W = [(f, "source_id in (" + ",".join(map(str, i[j:j + 400])) + ")", "source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, phot_g_mean_mag") for f, a, b in S for i in [ids[(ids >= a) & (ids <= b)]] for j in range(0, len(i), 400)]
    with ProcessPoolExecutor(NP) as ex: d = pd.concat([x for x in ex.map(one, W) if len(x)])
    d = d.rename(columns=dict(phot_g_mean_mag="G")); g = d.dropna(subset=["pmra", "pmdec"]); print("5. main table: %d of %d stars found, %d with a proper motion" % (len(d), len(ids), len(g)), flush=True); x = from_gaia(raw[["cluster", "source_id", "star_mass"]].merge(g, on="source_id"), c); x = x[(x.e < .3) & (np.hypot(x.v1, x.v2) < 30)]; f = T.centre_velocity(full(x, c)); y = f.merge(s[["cluster", "source_id", "R", "v1", "v2", "e"]], on=["cluster", "source_id"], suffixes=("", "_t")); dv = np.hypot(y.v1 - y.v1_t, y.v2 - y.v2_t); print("   difference of centred velocity against the table: median %.3f km/s, 90 percent below %.3f (expected from the errors of one set: median %.3f); of place: largest %.4f a" % (dv.median(), dv.quantile(.9), (1.177 * y.e).median(), (y.R - y.R_t).abs().max())); m = f.cluster.isin(s.cluster[small].unique()); report("   all clusters, fresh values", f); report("   half with few stars, fresh values", f[m].reset_index(drop=True))
def figure(s, c, J, D):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.5)); o = T.fit(s, np.array([0.])); P = T.profile(s, .05); q = o[0][3][T.groups(s)]; u = np.sqrt(q * T.G * s.mass / s.a / 6); B = np.array([0, .12, .25, .45, .8, 1.4]); Q = lambda t: np.array([np.percentile((np.hypot(t.v1, t.v2) / u)[t.R.between(x, y)], 40) for x, y in zip(B[:-1], B[1:])]); base = np.mean([Q(T.artificial(s, 0., o[0], j, P, D)) for j in range(12)], 0); X = [s.R[s.R.between(x, y)].median() for x, y in zip(B[:-1], B[1:])]
    for f, col in ((.04, "#d9a441"), (.1, "#b5533c")): y = np.mean([Q(T.artificial(s, f, o[0], 50 + j, P, D)) for j in range(12)], 0) / base; a.plot(X, y, color=col, lw=2); a.text(X[0] * .93, y[0], f"{100*f:.0f}% dark mass", color=col, ha="right", va="center")
    e = np.std([Q(T.artificial(s, 0., o[0], 200 + j, P, D)) for j in range(20)], 0) / base; a.axhline(1, color="#999", lw=1); a.text(X[0] * .93, 1.006, "none", color="#777", ha="right", va="bottom"); a.errorbar(X, Q(s) / base, e, fmt="o", color="#2b6c8f", ms=7); a.set_xscale("log"); a.set_xlim(.03, 1.5); a.set_xticks([.1, .2, .5, 1], ["0.1", "0.2", "0.5", "1"]); a.minorticks_off(); a.set_xlabel("distance from the centre (half-number radius = 1)"); a.set_ylabel("typical speed, no dark mass = 1"); a.set_title("Stars near the centre do not move faster", loc="left", fontsize=12); print("figure, left:", np.round(X, 3), np.round(Q(s) / base, 3), np.round(e, 3))
    d = J["2. half with few stars"]; k = 0
    for f, col, lab in ((0, "#777", "no dark mass"), (.04, "#d9a441", "4%: one black hole"), (.1, "#b5533c", "10%: two to three")): b.plot(d[f, .05][:, 5], np.full(len(d[f, .05]), k), "o", color=col, ms=8, alpha=.7); b.text(-31, k, lab, color=col, va="center"); k += 1
    b.axvline(d["data"][5], color="#2b6c8f", lw=2); b.text(d["data"][5] + .6, 2.55, "real clusters", color="#2b6c8f"); b.set_ylim(-.5, 2.8); b.set_xlim(-32, 30); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("log likelihood of 7% dark mass against none"); b.set_title("117 small clusters against artificial ones", loc="left", fontsize=12); fig.tight_layout(); fig.savefig(H + "/figure1.png", dpi=170)
if __name__ == "__main__": main()
