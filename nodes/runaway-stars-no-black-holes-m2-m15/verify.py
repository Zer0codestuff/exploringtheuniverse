"""Re-derive the numbers of this node from the public Gaia DR4 bulk files (about 8 GB of byte ranges, 10 to 20 minutes, 3 GB of memory). Needs numpy, pandas, scipy, pyarrow, requests (matplotlib for --figure).
Shipped input: clusters.csv (Baumgardt & Vasiliev positions, distances, motions, tidal radii; Harris 2010 metallicities) and the published numbers quoted below. Downloads are kept in cache/ next to this file."""
import os, sys, io, re, struct, time, numpy as np, pandas as pd, requests, pyarrow as pa, pyarrow.parquet as pq; from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); import orbits as T
HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; C = os.path.join(H, "cache"); os.makedirs(C, exist_ok=True); FAIL = []
def check(name, got, lo, hi): ok = lo <= got <= hi; FAIL.extend([] if ok else [name]); print("  %-78s %10.4g  [%g, %g] %s" % (name, got, lo, hi, "ok" if ok else "FAILED"), flush=True)
def rng(u, a, b):
    for i in range(8):
        try:
            r = requests.get(u, headers={"Range": f"bytes={a}-{b-1}"}, timeout=90)
            if r.status_code == 206 and len(r.content) == b - a: return r.content
        except Exception: pass
        time.sleep(1.5 ** i)
    raise IOError(u)
class Sparse(io.RawIOBase):
    """a remote file of which only some byte ranges were fetched"""
    def __init__(s, n, parts): s.n, s.p, s.o = n, sorted(parts), 0
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.o
    def seek(s, o, w=0): s.o = o if w == 0 else (s.o + o if w == 1 else s.n + o); return s.o
    def read(s, m=-1):
        m = s.n - s.o if m is None or m < 0 else m
        for a, b in s.p:
            if a <= s.o and s.o + m <= a + len(b): r = b[s.o - a:s.o - a + m]; s.o += m; return r
        raise IOError("range not fetched")
    def readinto(s, b): r = s.read(len(b)); b[:len(r)] = r; return len(r)
def files(p): return [(p + f, int(n)) for f, n in re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(HOST + p + "_data_file_sizes.txt", timeout=90).text)]
def table(f, n, cols, ids=None):
    """some columns of one bulk file; with ids only the row groups that can hold them"""
    u = HOST + f; a = max(n - 524288, 0); b = rng(u, a, n); l = struct.unpack("<I", b[-8:-4])[0] + 8
    if l > len(b): a = n - l; b = rng(u, a, n)
    m = pq.read_metadata(io.BytesIO(b)); N = m.schema.names; js = N.index("source_id"); G = []
    for i in range(m.num_row_groups):
        s = m.row_group(i).column(js).statistics
        if ids is None or s is None or np.searchsorted(ids, s.max, "right") > np.searchsorted(ids, s.min): G.append(i)
    if not G: return None
    R = []
    for i in G:
        for c in cols: q = m.row_group(i).column(N.index(c)); o = min(z for z in (q.dictionary_page_offset, q.data_page_offset) if z); R.append((o, o + q.total_compressed_size))
    R.sort(); M = [list(R[0])]
    for o, e in R[1:]:
        if o - M[-1][1] < 65536: M[-1][1] = max(e, M[-1][1])
        else: M.append([o, e])
    d = pq.ParquetFile(pa.PythonFile(Sparse(n, [(o, rng(u, o, e)) for o, e in M] + [(a, b)]), "r"), pre_buffer=False).read_row_groups(G, columns=cols).to_pandas(); return d if ids is None else d[np.isin(d.source_id.values, ids)]
def region(f):                                                               # source_id range of a bulk file from its name
    g = re.search(r"region=([0-9a-fA-F]+)", f)
    if g is None: return 0, 2**63 - 1
    g = g[1]; b, q = int(g[0], 16), g[1:]; lv = len(q); p = b * 4**lv + (int(q, 4) if q else 0); return p << (59 - 2 * lv), ((p + 1) << (59 - 2 * lv)) - 1
def rows(p, ids, cols):
    ids = np.sort(np.unique(np.asarray(ids, "int64"))); L = [(f, n) for f, n in files(p) if np.searchsorted(ids, region(f)[1], "right") > np.searchsorted(ids, region(f)[0])]
    with ThreadPoolExecutor(8) as ex: return pd.concat([d for d in ex.map(lambda z: table(*z, cols, ids), L) if d is not None and len(d)], ignore_index=True)
def cached(name, fn):
    p = os.path.join(C, name + ".parquet")
    if not os.path.exists(p): fn().to_parquet(p)
    return pd.read_parquet(p)
W = "source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error phot_g_mean_mag bp_rp ruwe radial_velocity radial_velocity_error tentative_parallax_bias".split()
def cone(d, ra, de, deg): return (np.sin(np.radians(d.dec)) * np.sin(np.radians(de)) + np.cos(np.radians(d.dec)) * np.cos(np.radians(de)) * np.cos(np.radians(d.ra - ra)) > np.cos(np.radians(deg))).values
def one(z):
    d = table(*z, W); d = d[d.radial_velocity.notna()]; d["m2"] = cone(d, T.M2["ra"], T.M2["dec"], 12); d["plx"] = d.parallax - d.tentative_parallax_bias; n = len(d); q = d.plx.where(d.plx.notna(), d.parallax + .045); g = (q > .2) & (d.parallax_error < .2 * q) & (d.ruwe < 1.4) & (d.radial_velocity_error < 10); s = T.cart(d.ra.values, d.dec.values, 1 / np.maximum(q.values, .01), d.pmra.values, d.pmdec.values, d.radial_velocity.values, "paper"); d["vgsr"] = np.where(g, np.sqrt((s[3:]**2).sum(0)), 0); d["plx_f"] = q
    d = d[d.m2 | (d.vgsr > 400)]; d["n"] = 0; d.iloc[:1, d.columns.get_loc("n")] = n; return d if len(d) else None
def catalogue():
    L = files("GaiaSourceWithRv/"); t = time.time(); R = []
    with ThreadPoolExecutor(8) as ex:
        for i, d in enumerate(ex.map(one, L)):
            if d is not None: R.append(d)
            if (i + 1) % 300 == 0: print("   file", i + 1, "of", len(L), "%.0f s" % (time.time() - t), flush=True)
    return pd.concat(R, ignore_index=True)
def field(ra, de, ids):                                                      # all stars near a cluster from the main table
    c = lambda d: d[(cone(d, ra, de, .42) & (d.phot_g_mean_mag < 18.5)) | np.isin(d.source_id, ids)]; return pd.concat([c(table(f, n, [w for w in W])) for f, n in files("GaiaSource/") if region(f)[0] <= ids[0] <= region(f)[1]], ignore_index=True)
CL = {6911870360985029632: ("A", 11.21, 816), 2685523104637923968: ("B", 10.76, 431), 2686021935024183552: ("2P", 11.47, 437)}; J = 898707303799931392
print("0. downloads"); cat = cached("velocity", catalogue); m2f = cached("m2", lambda: field(T.M2["ra"], T.M2["dec"], [2686021935024183552])); j = cached("j0731", lambda: field(0, 90, [J])).set_index("source_id").loc[J]
g = pd.read_csv(os.path.join(H, "clusters.csv")); m2f["plx"] = m2f.parallax - m2f.tentative_parallax_bias; R = np.hypot((m2f.ra - T.M2["ra"]), m2f.dec - T.M2["dec"]) * 60; pm = np.hypot(m2f.pmra - T.M2["pm"][0], m2f.pmdec - T.M2["pm"][1]); s = np.hypot(.15, np.hypot(m2f.pmra_error, m2f.pmdec_error))
print("1. parallaxes of the three M2 stars against M2 itself"); k = m2f[(m2f.ruwe < 1.2) & (R > 1.5) & (R < 12) & (pm < 2.5 * s) & (m2f.parallax.abs() < .5) & (m2f.phot_g_mean_mag < 15) & m2f.plx.notna()]; m = k.plx.median(); fac = 1.4826 * np.median(abs(k.plx - m) / k.parallax_error); em = 1.25 * k.plx.std() / len(k)**.5
print("   %d members, mean parallax %.4f +- %.4f mas (1/distance %.4f), error factor %.2f" % (len(k), m, em, 1 / 11.69, fac)); check("mean parallax of M2 [mas]", m, .082, .090); a = cat.drop_duplicates("source_id").set_index("source_id"); par = {}
for i, (n, dc, v) in CL.items(): p = a.plx[i]; e = np.hypot(fac * a.parallax_error[i], em); need = m + 1 / dc - 1 / 11.69; par[n] = (p, e, need); print("   star %-2s parallax %.4f +- %.4f, needed %.4f: %.1f sigma; distance %.1f kpc" % (n, p, e, need, (p - need) / e, 1 / p))
check("2P: sigma from the needed parallax", (par["2P"][0] - par["2P"][2]) / par["2P"][1], 3.7, 4.8); check("A: sigma", (par["A"][0] - par["A"][2]) / par["A"][1], 2., 2.9); check("B: sigma", (par["B"][0] - par["B"][2]) / par["B"][1], -.3, .9)
print("2. orbits (published numbers first, then DR4)"); r = np.random.default_rng(1); z = r.standard_normal((8, 20000)); z[:, 0] = 0
def m15(d, ed, pa_, pd_, ea, ed_, v, ev, cpm, cep, sun): return T.closest(T.cart(j.ra, j.dec, d + ed * z[0], pa_ + ea * z[1], pd_ + ed_ * z[2], v + ev * z[3], sun), T.cart(322.49304, 12.167, 10.71 + .0955 * z[4], cpm[0] + cep * z[5], cpm[1] + cep * z[6], -106.9 + .2 * z[7], sun), 35, .1)
q, t, v = m15(1.2952, .0131, 47.963, -83.666, .041, .035, 196.68, 6.97, (-.659, -3.803), .024, "paper"); print("   J0731+3717, published numbers: %.0f pc, %.1f Myr, %.0f km/s (paper 58, 21, 548); half of the error draws miss by more than %.0f pc" % (q[0], t[0], v[0], np.median(q))); check("control: closest approach [pc]", q[0], 40, 75); check("control: relative speed [km/s]", v[0], 540, 556)
q, t, v = m15(1.2952, .0131, j.pmra, j.pmdec, j.pmra_error, j.pmdec_error, 196.68, 6.97, (-.628, -3.809), .02, "new"); print("   with DR4 motions: %.0f pc, inside the tidal radius (132 pc) %.2f of draws" % (q[0], (q < 132.1).mean())); check("J0731 with DR4: share of draws inside", (q < 132.1).mean(), .5, .62)
print("3. M2: stars that seem to come from it, against fake clusters in the same field"); d = cat[cat.m2 & (cat.ruwe < 1.4) & cat.plx.notna() & (cat.radial_velocity_error < 10) & cat.bp_rp.notna()].drop_duplicates("source_id").reset_index(drop=True)
gb = m2f[(m2f.ruwe < 1.2) & (R > 1) & (R < 12) & (pm < 2 * s) & (m2f.phot_g_mean_mag < 17.2) & (m2f.bp_rp > .85)]; b = np.arange(12.4, 17.21, .4); col = [gb.bp_rp[gb.phot_g_mean_mag.between(l, h)].median() for l, h in zip(b[:-1], b[1:])]
def st(e): x = e.phot_g_mean_mag - 5 * np.log10(e.dist / 11.69); c = abs(e.bp_rp - np.interp(x, (b[1:] + b[:-1]) / 2, col)) < .1; return dict(all=len(e), giant_branch=int(c.sum()), faster_400=int((e.vrel > 400).sum()), like_B=int(((e.miss < 45) & (e.dv.abs() > 300)).sum()))
e = T.near_m2(d, T.M2["ra"], T.M2["dec"]); real = st(e); fut = st(T.near_m2(d, T.M2["ra"], T.M2["dec"], 1)); F = pd.DataFrame([st(T.near_m2(d, *p)) for p in T.fakes_m2()]); F.to_csv(os.path.join(H, "m2_fake_clusters.csv"), index=False); print("   real past", real, "\n   real future", fut, "\n   %d fake clusters: mean" % len(F), F.mean().round(1).to_dict(), "scatter", F.std().round(1).to_dict())
check("stars traced to M2", real["all"], 60, 72); check("stars that will reach M2 in future", fut["all"], 48, 60); check("mean of the fake clusters", F["all"].mean(), 62, 75); check("scatter of the fake clusters", F["all"].std(), 12, 21); check("like star B: real", real["like_B"], 2, 4); check("like star B: fake mean", F.like_B.mean(), 2.2, 4)
for i, (n, dc, v) in CL.items(): y = e[e.source_id == i]; print("   star", n, "still passes: %.0f pc at %.1f kpc, %.0f km/s" % (y.miss.iloc[0], y.dist.iloc[0], y.vrel.iloc[0]) if len(y) else "no longer passes")
check("2P passes (0 = no)", int((e.source_id == 2686021935024183552).sum()), 0, 0); nb = int(((m2f.phot_g_mean_mag < 13.3) & (R < 12) & (np.hypot(m2f.pmra - T.M2["pm"][0], m2f.pmdec - T.M2["pm"][1]) < 3 * np.hypot(.2, np.hypot(m2f.pmra_error, m2f.pmdec_error)))).sum()); print("   giants of M2 as bright as B: %d; one lost in 2.6 Myr means %.0f percent per 100 Myr, at least %.1f (95 percent)" % (nb, 100 / nb / 2.63 * 100, .0513 * 100 / nb / 2.63 * 100)); check("giants of M2 with G < 13.3", nb, 45, 62)
print("4. fast stars against all clusters"); f = cat[(cat.vgsr > 400) & (cat.radial_velocity_error < 3)].drop_duplicates("source_id"); f = f.assign(plx=f.plx_f); f = f[T.k * np.hypot(f.pmra, f.pmdec) / f.plx > 100].reset_index(drop=True); print("   fast stars", len(f)); check("fast stars", len(f), 1200, 1300)
def metal(): x = rows("Astrophysical_parameters/ApRvs/", f.source_id, ["source_id", "mh_gspspec_calib"]); y = rows("Astrophysical_parameters/ApXp/", f.source_id, ["source_id", "mh_gspphot"]); return f[["source_id"]].merge(x.drop_duplicates("source_id"), how="left").merge(y.drop_duplicates("source_id"), how="left")
M = cached("metal", metal).set_index("source_id"); fe = f.source_id.map(M.mh_gspspec_calib.fillna(M.mh_gspphot).astype(float)); fc = dict(zip(g.name, g.feh)); D = 1 / f.plx
rp = T.all_clusters(f, g, [(0, 0)]); print("   real sky: %d pairs inside a tidal radius" % len(rp)); check("real pairs", len(rp), 14, 18); tab = []
for mod in ("standard", "heavy"):
    P = T.all_clusters(f, g, T.SETS, mod); dd = P.source_id.map(dict(zip(f.source_id, D))); print("   %s Galaxy: %d pairs in %d fake cluster sets" % (mod, len(P), len(T.SETS)))
    for lab, lo, hi, cut in (("all, 0 to 5 kpc", 0, 5.1, 9), ("nearer than 2 kpc", 0, 2, 9), ("nearer than 2 kpc, all as poor in metals as M15 ([M/H] < -2)", 0, 2, -2)):
        S = (D >= lo) & (D < hi); x = P[(dd >= lo) & (dd < hi)]; Z = fe[S].dropna().values if cut == 9 else fe.dropna().values; Z = Z[Z < cut]; w = np.array([np.nan if not np.isfinite(fc[c]) else (abs(Z - fc[c]) < .2).mean() for c in x.cluster]); w = np.where(np.isnan(w), np.nanmean(w), w); o = 943 / S.sum() / len(T.SETS); tab.append(dict(galaxy=mod, stars=lab, pairs=len(x) * o, matched=w.sum() * o, error=(w**2).sum()**.5 * o)); print("      per 943 stars, %-62s %.1f pairs, %.2f +- %.2f with the metallicity of the cluster" % (lab, len(x) * o, w.sum() * o, (w**2).sum()**.5 * o))
tab = pd.DataFrame(tab); tab.round(3).to_csv(os.path.join(H, "chance_rate.csv"), index=False); check("chance pairs per 943 stars", tab.pairs[0], 7, 10); check("with metallicity match, all", tab.matched[0], 1.05, 1.5); check("with metallicity match, nearer than 2 kpc", tab.matched[1], .5, 1.05); check("extreme case", tab.matched[2], .05, .32); check("heavy Galaxy, all", tab.matched[3], 1.3, 1.9)
if "--figure" in sys.argv:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); fig, ax = plt.subplots(1, 3, figsize=(14, 4.3))
    for i, n in enumerate(("A", "B", "2P")): p, er, need = par[n]; ax[0].errorbar(i, p, er, fmt="o", color="#1f5fa8", ms=8, capsize=4, label="Gaia DR4" if i == 0 else None); ax[0].plot([i - .3, i + .3], [need] * 2, color="#c8501e", lw=3, label="needed to come from M2" if i == 0 else None); ax[0].text(i + .12, p, "%.1f sigma" % ((p - need) / er), va="center", fontsize=10)
    ax[0].set_xticks(range(3), ["star A", "star B", "star 2P"]); ax[0].set_xlim(-.5, 2.75); ax[0].set_ylim(.06, .19); ax[0].set_ylabel("parallax [mas]"); ax[0].legend(frameon=False, loc="upper left"); ax[0].set_title("M2: distances of the claimed stars", fontsize=12)
    ax[1].hist(F["all"], np.arange(20, 121, 10), color="#b9c4d0"); ax[1].set_ylim(0, 1.18 * ax[1].get_ylim()[1]); ax[1].axvline(real["all"], color="#c8501e", lw=3); ax[1].text(real["all"] + 2, ax[1].get_ylim()[1] * .98, "real M2: %d" % real["all"], color="#c8501e", va="top"); ax[1].set_xlabel("stars traced back to the cluster"); ax[1].set_ylabel("fake clusters"); ax[1].set_title("M2: %d fake clusters do as well" % len(F), fontsize=12)
    w = [tab.matched[0], tab.matched[1], tab.matched[2]]; ax[2].bar(range(3), w, color="#b9c4d0", width=.6); ax[2].axhline(1, color="#c8501e", lw=3); ax[2].text(2.42, 1.03, "found: 1 (J0731+3717)", color="#c8501e", ha="right"); [ax[2].text(i, y + .03, "%.1f" % y, ha="center") for i, y in enumerate(w)]; ax[2].set_xticks(range(3), ["all stars", "nearer than\n2 kpc", "all as metal-\npoor as M15"]); ax[2].set_ylim(0, 1.6); ax[2].set_ylabel("matches by chance in 943 stars"); ax[2].set_title("M15: what the search finds by chance", fontsize=12); fig.tight_layout(); fig.savefig(os.path.join(H, "figure1.png"), dpi=150)
print("FAILED: " + ", ".join(FAIL) if FAIL else "ALL CHECKS PASSED"); sys.exit(bool(FAIL))
