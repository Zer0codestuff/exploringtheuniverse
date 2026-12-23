"""Re-derive the numbers of this node from public data: orbits and magnitudes from the Gaia DR4 bulk files (about 20 GB of byte ranges, 10 to 20 minutes), cluster members from Hunt & Reffert 2024 (VizieR J/A+A/686/A42), ground-based orbits from ORB6.
Needs numpy, pandas, scipy, pyarrow, requests (matplotlib for --figure) and 4 GB of memory. Downloads are kept in cache/ next to this file."""
import gc, resource, os, sys, io, re, struct, time, numpy as np, pandas as pd, requests, pyarrow as pa, pyarrow.parquet as pq; from concurrent.futures import ThreadPoolExecutor; from scipy.spatial import cKDTree
H = os.path.dirname(os.path.abspath(__file__)); HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; C = os.path.join(H, "cache"); os.makedirs(C, exist_ok=True); FAIL = []; D = np.pi / 180; K = 60; rg = np.random.default_rng(11)
def check(name, got, lo, hi): ok = lo <= got <= hi; FAIL.extend([] if ok else [name]); print("  %-86s %10.4g  [%g, %g] %s" % (name, got, lo, hi, "ok" if ok else "FAILED"), flush=True)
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
    d = pq.ParquetFile(pa.PythonFile(Sparse(n, [(o, rng(u, o, e)) for o, e in M] + [(a, b)]), "r"), pre_buffer=False).read_row_groups(G, columns=cols).to_pandas(); return d if ids is None else d[ids[np.minimum(np.searchsorted(ids, d.source_id.values), len(ids) - 1)] == d.source_id.values]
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
def text(name, url):
    p = os.path.join(C, name)
    if not os.path.exists(p):
        for i in range(6):
            try:
                r = requests.get(url, timeout=300)
                if r.status_code == 200 and len(r.content) > 50000: open(p, "wb").write(r.content); break
            except Exception: pass
            time.sleep(5 * 2 ** i)
    return p
def tsv(name, tab, cols):
    t = pd.read_csv(text(name, "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/686/A42/" + tab + "&-out.max=unlimited&-out=" + cols), sep="\t", comment="#", dtype=str).iloc[2:]; return t.apply(lambda x: x.str.strip())
# ---------------------------------------------------------------- 1. data
NSS = "Non-single_stars/NssTwoBodyOrbit/"; GS = "GaiaSource/"; T = ["Orbital", "OrbitalAlternative", "AstroSpectroSB1", "AstroSpectroSB2"]; W = "source_id solution_type ra dec pmra pmdec period significance inclination inclination_error pos_ascending_node pos_ascending_node_error".split()
def orbit(z): d = table(*z, W); return d[d.solution_type.isin(T) & d.inclination.notna() & d.pos_ascending_node.notna()]
def pool(fn, L):
    with ThreadPoolExecutor(8) as ex: return pd.concat([d for d in ex.map(fn, L) if d is not None and len(d)], ignore_index=True)          # empty tables are left out: they would turn the 64-bit ids into floats
print("1. Data", flush=True); orb = cached("orbits", lambda: pool(orbit, files(NSS))); orb["solution_type"] = orb.solution_type.astype("category"); ids = np.sort(orb.source_id.unique()); G = cached("gmag", lambda: rows(GS, ids, ["source_id", "phot_g_mean_mag"])); assert G.source_id.dtype == "int64"
print("   orbits with inclination and node %d, stars with two rows %d, magnitudes %d" % (len(orb), orb.source_id.duplicated().sum(), len(G)))
cl = tsv("clusters.tsv", "clusters", "Name,ID,Type,dist50,logAge50"); cl["ID"] = cl.ID.astype(int); mb = tsv("members.tsv", "members", "ID,GaiaDR3,Prob"); mb = pd.DataFrame(dict(ID=mb.ID.astype(int), sid=mb.GaiaDR3.astype("int64"), Prob=mb.Prob.astype(float)))
def one(d): return d.assign(alt=d.solution_type == "OrbitalAlternative").sort_values(["alt", "source_id"], kind="stable").drop_duplicates("source_id").sort_values("source_id").reset_index(drop=True)      # one row per star
def quant(i, n): i, n = i * D, n * D; s = np.sin(i)**2; return np.stack([np.cos(i)**2, s * np.cos(2 * n), s * np.sin(2 * n), np.cos(i)], -1)
def xyz(r, e): return np.c_[np.cos(e * D) * np.cos(r * D), np.cos(e * D) * np.sin(r * D), np.sin(e * D)]
class Sample:
    """members with their 300 best field orbits (sky, G, period, significance); the first 60 give the local mean and the fakes"""
    def __init__(s, cut=20, single=True):
        d = orb[(orb.inclination_error < cut) & (orb.pos_ascending_node_error < cut) & (orb.period > 0) & (orb.significance > 0)]; d = one(d) if single else d; d = d.assign(G=G.set_index("source_id").phot_g_mean_mag.reindex(d.source_id).values); d = d[d.G.notna()].reset_index(drop=True); s.d = d; s.X = xyz(d.ra.values, d.dec.values); s.H = np.c_[d.G / .5, np.log10(d.period) / .1, np.log10(d.significance) / .15]
        s.fi = np.flatnonzero(~d.source_id.isin(mb.sid).values); s.t = cKDTree(np.c_[s.X[s.fi] / (3 * D), s.H[s.fi]]); m = mb[(mb.Prob > .5) & mb.ID.isin(cl.ID[cl.Type.isin(["o", "m"])])].sort_values("Prob", ascending=False, kind="stable").drop_duplicates("sid"); x = m.merge(pd.DataFrame(dict(sid=d.source_id, row=d.index)), on="sid"); s.m = x.row.values; s.prob = x.Prob.mean()
        s.ID, s.c = np.unique(x.ID.values, return_inverse=True); s.A = quant(d.inclination.values, d.pos_ascending_node.values); _, j = s.t.query(np.c_[s.X[s.m] / (3 * D), s.H[s.m]], 300, workers=3); s.f = s.A[s.fi[j]]; s.mem = s.A[s.m]; s.mu = s.f[:, :K].mean(1); s.sd = (s.f[:, :K] - s.mu[:, None]).std((0, 1)); s.N = len(s.c); s.n = np.bincount(s.c); s.pairs = (s.n * (s.n - 1) / 2).sum(); s.a = np.arange(s.N); s.r = s.n >= 10; s.pn = np.sqrt(3 * s.n[s.r] * (s.n[s.r] - 1) / 2)
    def sums(s, q, mu=None, w=1.):
        """per cluster: sum over all pairs of the product of the scaled quantities"""
        u = (q - (s.mu if mu is None else mu)) / s.sd * np.reshape(w, (-1, 1)); return (np.stack([np.bincount(s.c, u[:, k], len(s.n)) for k in range(4)], 1)**2 - np.stack([np.bincount(s.c, u[:, k]**2, len(s.n)) for k in range(4)], 1)) / 2
    def stat(s, p): z = p[s.r, :3].sum(1) / s.pn; return p[:, :3].sum() / s.pairs, z.max(), p[:, 3].sum() / s.pairs
    def fake(s): return s.f[s.a, rg.integers(0, K, s.N)]
    def aligned(s, f):
        """a share f of the members of every cluster gets, out of its 300 field orbits, the one nearest to a random common axis"""
        ax = rg.normal(size=(len(s.n), 3)); ax /= np.linalg.norm(ax, axis=1)[:, None]; t = quant(np.degrees(np.arccos(ax[:, 2])), np.degrees(np.arctan2(ax[:, 1], ax[:, 0])))[s.c]; q = s.fake(); b = ((s.f - t[:, None])**2).sum(-1).argmin(1); h = rg.random(s.N) < f; q[h] = s.f[s.a, b][h]; return q
# ---------------------------------------------------------------- 2. are the angles real: ground-based orbits
print("2. Gaia angles against ground-based orbits (ORB6)"); S = Sample(); R = []
for l in open(text("orb6.txt", "https://www.astro.gsu.edu/wds/orb6/orb6orbits.txt"), errors="replace"):
    if not re.match(r"\d{6}\.\d\d[+-]\d{6}", l): continue
    try: R.append(((int(l[0:2]) + int(l[2:4]) / 60 + float(l[4:9]) / 3600) * 15, (1 if l[9] == "+" else -1) * (int(l[10:12]) + int(l[12:14]) / 60 + float(l[14:18]) / 3600), float(l[81:92]) * {"d": 1, "y": 365.25, "h": 1 / 24, "m": 1 / 1440, "c": 36525}[l[92]], float(l[125:134]), float(l[143:151]), l[233:234]))
    except (ValueError, KeyError): pass
o = pd.DataFrame(R, columns="ra de P i n grade".split()); o = o[(o.P > 70) & (o.P < 2200)]; d = S.d; pm = d.pmra.fillna(0).values / 3.6e6 * 17.5, d.pmdec.fillna(0).values / 3.6e6 * 17.5
sep, j = cKDTree(xyz(d.ra.values - pm[0] / np.cos(d.dec.values * D), d.dec.values - pm[1])).query(xyz(o.ra.values, o.de.values)); g = d.iloc[j]; w = (sep / D * 3600 < 5) & (np.abs(np.log(g.period.values / o.P.values)) < .1); o, g = o[w], g[w]; g0 = g
iso = np.array([1 / 3, 0, 0, 0]), np.sqrt([4 / 45, 4 / 15, 4 / 15, 1 / 3]); P = (quant(o.i.values, o.n.values) - iso[0]) / iso[1] * (quant(g.inclination.values, g.pos_ascending_node.values) - iso[0]) / iso[1]; good = o.grade.isin(list("123")).values; keep = np.sqrt(P[:, :3].sum(1).mean() / 3)
check("orbits with the same period in both", len(o), 200, 260); check("agreement, best ground orbits (1 = perfect, 0 = random)", P[good, :3].sum(1).mean() / 3, .85, 1.12); check("agreement, all ground orbits", P[:, :3].sum(1).mean() / 3, .65, .82); check("sense of rotation, all", P[:, 3].mean(), .8, 1.02); check("mean member probability", S.prob, .86, .89)
dil = .7 * keep * S.prob; print("   70 percent of true orbits aligned would look like a share of %.2f here" % dil); check("diluted share", dil, .48, .56)
# ---------------------------------------------------------------- 3. pairs inside clusters
print("3. Pairs of orbits inside clusters"); real = S.sums(S.mem); A, B, Cc = S.stat(real); F = np.array([S.stat(S.sums(S.fake())) for _ in range(4000)]); pv = [(F[:, k] >= v).mean() for k, v in enumerate((A, B, Cc))]
print("   A %.4f, B %.2f, C %.4f; fake sets A %.4f +- %.4f, C %.4f +- %.4f; p %s" % (A, B, Cc, F[:, 0].mean(), F[:, 0].std(), F[:, 2].mean(), F[:, 2].std(), np.round(pv, 3)))
print("   member stars with an orbit: %d, pairs %d" % (S.N, S.pairs)); check("member stars with an orbit", S.N, 11300, 11480); check("clusters with a pair", (S.n > 1).sum(), 2050, 2100); check("pairs", S.pairs, 46300, 47400); check("A, common axis, mean of all pairs (3 = all aligned)", A, -.003, .003); check("   scatter of the fakes", F[:, 0].std(), .0073, .0088); check("B, best single cluster, probability", pv[1], .6, .82); check("C, same sense of rotation, probability (limit 0.0033)", pv[2], .07, .13)
J = {f: np.array([S.stat(S.sums(S.aligned(f))) for _ in range(300)]) for f in (.08, .1, .15, .52)}; lim = np.quantile(F[:, 0], 1 - .01 / 3); check("share 0.08 in every cluster: trials above the real A", (J[.08][:, 0] > A).mean(), .95, 1); check("share 0.15 would have been discovered", (J[.15][:, 0] > lim).mean(), .98, 1)
# ---------------------------------------------------------------- 4. what is excluded
print("4. Limits"); z = real[S.r, :3].sum(1) / S.pn; q = {f: np.array([S.sums(S.aligned(f))[S.r, :3].sum(1) / S.pn for _ in range(500)]) for f in (.7, dil)}; p7 = ((q[.7] <= z).sum(0) + 1) / 501; pd7 = ((q[dil] <= z).sum(0) + 1) / 501
check("clusters with 10 or more orbits", S.r.sum(), 195, 201); check("   that exclude a share of 70 percent (99 percent confidence)", (p7 < .01).sum(), 130, 155); check("   the same after dilution", (pd7 < .01).sum(), 55, 85)
I = [S.sums(S.aligned(dil)) for _ in range(150)]; Z = [S.sums(S.fake()) for _ in range(150)]; mix = {x: np.mean([np.where((rg.random(len(S.n)) < x)[:, None], I[k % 150], Z[rg.integers(150)])[:, :3].sum() / S.pairs > A for k in range(3000)]) for x in (.01, .02, .03, .04, .05)}; print("   share of clusters aligned at 70 percent (diluted), trials above the real A:", {k: float(round(v, 3)) for k, v in mix.items()}); check("4 percent of the clusters aligned: trials above the real A", mix[.04], .95, 1)
k = np.flatnonzero(S.ID == cl.ID[cl.Name == "NGC_6819"].iloc[0])[0]; v = real[k, :3].sum(); y = np.array([S.sums(S.aligned(.7))[k, :3].sum() for _ in range(1500)]); check("NGC 6819: orbits", S.n[k], 10, 10); check("NGC 6819: chance of its value or less at 70 percent", (y <= v).mean(), 0, .006); y = np.array([S.sums(S.aligned(dil))[k, :3].sum() for _ in range(1500)]); check("   after dilution", (y <= v).mean(), .003, .03)
inc = S.d.inclination.values; tilt = np.minimum(inc, 180 - inc); me = S.m[S.c == k]; ra0, de0 = S.d.ra.values[me].mean(), S.d.dec.values[me].mean(); fd = S.fi[(np.abs(S.d.ra.values[S.fi] - ra0) < 8) & (np.abs(S.d.dec.values[S.fi] - de0) < 6)]; p40 = (tilt[fd] < 40).mean(); iso40 = 1 - np.cos(40 * D); eff = (p40 / iso40) / ((1 - p40) / (1 - iso40)); sh = dil * eff / (dil * eff + 1 - dil)
print("   NGC 6819, angle between orbit axis and line of sight:", np.sort(tilt[me]).round(0).astype(int).tolist()); check("NGC 6819: orbits seen within 40 deg of pole-on (spins: about 20 deg claimed)", (tilt[me] < 40).sum(), 0, 0); check("   field share there (random 0.23)", p40, .11, .15); check("   chance of none, if the claim held for orbits, with dilution and Gaia's lower yield", ((1 - sh) * (1 - p40)) ** len(me), .001, .008)
k = np.flatnonzero(S.ID == cl.ID[cl.Name == "NGC_6791"].iloc[0]); print("   NGC 6791: %d orbits, no statement possible" % (S.n[k[0]] if len(k) else 0))
# ---------------------------------------------------------------- 5. attacks
print("5. Attacks"); cen = np.stack([np.bincount(S.c, S.X[S.m][:, i]) for i in range(3)], 1); cen /= np.linalg.norm(cen, axis=1)[:, None]; t2 = cKDTree(np.c_[S.X[S.fi] / (.4 * D), S.H[S.fi] * .3]); out = []
for _ in range(30):                                                          # every cluster moved by 3 to 8 deg, members replaced by distinct field orbits near the moved places
    v = np.cross(cen, rg.normal(size=cen.shape)); v /= np.linalg.norm(v, axis=1)[:, None]; an = (rg.uniform(3, 8, len(cen)) * D)[S.c][:, None]; x, w = S.X[S.m], v[S.c]; x = x * np.cos(an) + np.cross(w, x) * np.sin(an) + w * (w * x).sum(1)[:, None] * (1 - np.cos(an)); _, j = t2.query(np.c_[x / (.4 * D), S.H[S.m] * .3], 40, workers=3); used = set(); g = np.empty(S.N, int)
    for i in range(S.N): b = next(b for b in j[i] if b not in used); used.add(b); g[i] = S.fi[b]
    _, j = S.t.query(np.c_[S.X[g] / (3 * D), S.H[g]], K + 1, workers=3); out.append(S.stat(S.sums(S.A[g], S.A[S.fi[j[:, 1:]]].mean(1))))
out = np.array(out); check("moved clusters: mean A", out[:, 0].mean(), -.006, .006); check("moved clusters: scatter of A", out[:, 0].std(), .006, .0125)
ci = cl.set_index("ID").reindex(S.ID); dist, age = ci.dist50.astype(float).values[S.c], ci.logAge50.astype(float).values[S.c]; per, mag = S.d.period.values[S.m], S.d.G.values[S.m]; ra = S.d.ra.values[S.m]; SP = {"period short": per < np.median(per), "period long": per >= np.median(per), "bright": mag < np.median(mag), "faint": mag >= np.median(mag), "nearer than 500 pc": dist < 500, "500 to 1000 pc": (dist >= 500) & (dist < 1000), "beyond 1000 pc": dist >= 1000, "younger than 32 Myr": age < 7.5, "32 to 200 Myr": (age >= 7.5) & (age < 8.3), "200 Myr to 1 Gyr": (age >= 8.3) & (age < 9), "older than 1 Gyr": age >= 9, "ra below 180": ra < 180, "ra above 180": ra >= 180}; big = []
for l, w in SP.items(): r0 = S.sums(S.mem, w=w).sum(0); f0 = np.array([S.sums(S.fake(), w=w).sum(0) for _ in range(300)]); a1, c1 = r0[:3].sum() / f0[:, :3].sum(1).std(), r0[3] / f0[:, 3].std(); big += [abs(a1), abs(c1)]; print("   %-20s orbits %5d  A %5.1f sigma  C %5.1f sigma" % (l, w.sum(), a1, c1))
check("largest of the 26 split values in sigma", max(big), 1, 3.3)
s5 = Sample(5); a5 = s5.stat(s5.sums(s5.mem))[0]; f5 = np.std([s5.stat(s5.sums(s5.fake()))[0] for _ in range(400)]); check("only angle errors below 5 deg: A in sigma", a5 / f5, -.6, .8)
del s5, I, Z, t2, d; S.t = S.X = S.H = S.A = S.d = S.f = S.fi = None; gc.collect()                    # memory
sb = Sample(20, single=False); ab = sb.stat(sb.sums(sb.mem)); check("TRAP: stars with two rows kept, false A in units of the scatter", ab[0] / F[:, 0].std(), 2.5, 4)
if "--figure" in sys.argv:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}); fig, ax = plt.subplots(1, 3, figsize=(14, 4.3)); blue, grey, red = "#2f6db3", "#b9c4d0", "#c8501e"
    ax[0].hist(F[:, 0], 50, color=grey, density=True); ax[0].axvline(A, color=red, lw=2.5); ax[0].set_ylim(0, 66); ax[0].set_xlim(-.035, .085); ax[0].text(A + .002, 61, "real clusters", color=red); ax[0].hist(J[.1][:, 0], 25, density=True, histtype="step", color=blue, lw=1.8); ax[0].text(.052, 25, "if 10 percent of\nthe orbits shared\nan axis", color=blue); ax[0].set(xlabel="agreement of two orbits (3 = same axis)", yticks=[], title="No common axis"); ax[0].text(-.034, 25, "fake\nclusters", color="#66717d")
    nn = S.n[S.r]; ax[1].scatter(nn, z, s=16, color=red, label="%d real clusters" % S.r.sum(), zorder=3); u = np.unique(nn); ax[1].errorbar(nn, np.median(q[dil], 0), yerr=np.abs(np.quantile(q[dil], [.16, .84], axis=0) - np.median(q[dil], 0)), fmt="none", ecolor=grey, lw=1); ax[1].scatter(nn, np.median(q[dil], 0), s=12, color=blue, label="expected if 70 percent of the orbits\nshared an axis (claim for spins)"); ax[1].set(xscale="log", xlabel="orbits in the cluster", ylabel="alignment signal (random = 0)", title="Cluster by cluster"); ax[1].set_xticks([10, 20, 40, 80], [10, 20, 40, 80]); ax[1].minorticks_off(); ax[1].legend(frameon=False, loc="upper left", fontsize=9)
    ax[2].scatter(o.i[~good], g0.inclination.values[~good], s=9, color=grey, label="lower quality"); ax[2].scatter(o.i[good], g0.inclination.values[good], s=16, color=blue, label="best ground orbits"); ax[2].plot([0, 180], [0, 180], color="k", lw=.8); ax[2].set(xlabel="inclination from the ground [deg]", ylabel="inclination from Gaia [deg]", title="Check: Gaia sees the true orientation", xticks=[0, 60, 120, 180], yticks=[0, 60, 120, 180]); ax[2].legend(frameon=False, fontsize=9); fig.tight_layout(); fig.savefig(os.path.join(H, "figure1.png"), dpi=150)
print("   peak memory %.1f GB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)); print("\nALL CHECKS PASSED" if not FAIL else "\nFAILED: " + ", ".join(FAIL)); sys.exit(bool(FAIL))
