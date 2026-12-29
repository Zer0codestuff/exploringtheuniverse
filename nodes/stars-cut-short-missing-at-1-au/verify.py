"""Checks the node from public data: DR4 orbits and photometry (ESA bulk archive, only the needed columns), 2MASS (IRSA). Written apart from the analysis code.
verify.py [processes]   about 9 minutes, 3 GB of memory.
Shipped helpers: quiet_red_dwarfs.csv.gz (Gaia + 2MASS photometry of single red dwarfs), cooling.csv.gz (white dwarf light, Montreal tables), mist_giants.csv (radii and lifetimes, MIST), temmink_2023_limits.csv (limits for calm transfer, CDS J/A+A/669/A45), own_orbits.csv (own fits to raw epochs)."""
import io, os, re, sys, time, threading, multiprocessing as mp, numpy as np, pandas as pd, requests, pyarrow as pa, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); B = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; YR = 365.25; TL = threading.local()
# ---------------------------------------------------------------- sparse reading of remote Parquet files
def get(u, a, b):
    for k in range(9):
        try:
            if not hasattr(TL, "s"): TL.s = requests.Session()
            r = TL.s.get(u, headers={"Range": f"bytes={a}-{b - 1}"}, timeout=(20, 120))
            if r.status_code == 206 and len(r.content) == b - a: return r.content
        except requests.RequestException: TL.__dict__.pop("s", None)
        time.sleep(min(60, 2**k))
    raise IOError(u)
class Holes(io.RawIOBase):
    def __init__(s, n): s.n, s.p, s.d = n, 0, []
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.p
    def seek(s, o, w=0): s.p = o if w == 0 else s.p + o if w == 1 else s.n + o; return s.p
    def read(s, k=-1):
        a = s.p; b = s.n if k < 0 else min(a + k, s.n)
        for x, y in s.d:
            if x <= a and b <= x + len(y): s.p = b; return y[a - x:b - x]
        raise IOError("hole")
def table(u, size, cols):
    f = Holes(size); t = min(1 << 18, size); y = get(u, size - t, size); n = int.from_bytes(y[-8:-4], "little") + 8
    if n > t: y = get(u, size - n, size)
    f.d.append((size - len(y), y)); P = pq.ParquetFile(f); S = []
    for g in range(P.metadata.num_row_groups):
        for c in range(P.metadata.num_columns):
            x = P.metadata.row_group(g).column(c)
            if x.path_in_schema.split(".")[0] in cols: a = x.data_page_offset if x.dictionary_page_offset is None else min(x.data_page_offset, x.dictionary_page_offset); S.append([a, a + x.total_compressed_size])
    S.sort(); M = [S[0]]
    for a, b in S[1:]:
        if a - M[-1][1] < 1 << 16: M[-1][1] = max(b, M[-1][1])
        else: M.append([a, b])
    f.d += [(a, get(u, a, b)) for a, b in M]; return pq.ParquetFile(f).read(columns=cols, use_threads=False)
def files(p):
    r = requests.get(B + p + "/_data_file_sizes.txt", timeout=60); r.raise_for_status(); L = sorted(set(re.findall(r"data/\S+?\.parquet", r.text)))
    with ThreadPoolExecutor(12) as x: return [(B + p + "/" + k, n) for k, n in zip(L, x.map(lambda k: int(requests.head(B + p + "/" + k, timeout=60).headers["Content-Length"]), L))]
# ---------------------------------------------------------------- masses
eggleton = lambda q: .49 * q**(2 / 3) / (.6 * q**(2 / 3) + np.log1p(q**(1 / 3)))
def host(mk): x = mk - 7.5; return 10**(-.642 + x * (-.208 + x * (-8.43e-4 + x * (7.87e-3 + x * (1.42e-4 - 2.13e-4 * x)))))      # Mann et al. 2019
def dark(pull, M):      # pull = a0 / (parallax P^(2/3)) = m / (m + M)^(2/3), by bisection
    lo, hi = np.zeros_like(M), np.full_like(M, 5.)
    for _ in range(50): m = (lo + hi) / 2; up = m / (m + M)**(2 / 3) < pull; lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return (lo + hi) / 2
edge = lambda M: np.maximum(.30, np.interp(M, [.44, .48], [.283, .334]))      # largest mass that red dwarfs can fake, plus 0.02
OC = ["source_id", "solution_type", "ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "period", "period_error", "eccentricity", "semi_major_axis", "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes", "significance"]
def orbits(a):
    d = table(*a, OC).to_pandas(); d = d[(d.parallax > 30 * d.parallax_error) & d.period.between(.3 * YR, 5.5 * YR) & (d.period_error < .05 * d.period) & (d.significance > 12) & d.solution_type.isin(["Orbital", "AstroSpectroSB1", "OrbitalAlternative", "OrbitalPoorlyConstrained"])]; t = [d[c + "_thiele_innes"].astype(float) for c in "abfg"]; u = sum(x * x for x in t) / 2; v = t[0] * t[3] - t[1] * t[2]; d["a0"] = np.sqrt(u + np.sqrt((u * u - v * v).clip(lower=0))).fillna(d.semi_major_axis); return d.drop(columns=OC[11:16])
def init(i): global IDS; IDS = i
def many(a):      # one process reads several files at once: most of the time is waiting for the network
    with ThreadPoolExecutor(5) as x: return pd.concat(x.map(a[0], a[1]), ignore_index=True)
cut = lambda f, L, n=15: [(f, L[i:i + n]) for i in range(0, len(L), n)]
def light(a):
    T = table(*a, ["source_id", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag"]); i = T["source_id"].to_numpy(); j = np.minimum(np.searchsorted(IDS, i), len(IDS) - 1); return T.filter(pa.array(IDS[j] == i)).to_pandas()
def twomass(d):
    from astropy.table import Table
    R = []
    for i in range(0, len(d), 3000):
        q = d.iloc[i:i + 3000]; T = Table(dict(k=np.arange(len(q)), ra=(q.ra - 17.5 * q.pmra / 3.6e6 / np.cos(np.radians(q.dec))).values, dec=(q.dec - 17.5 * q.pmdec / 3.6e6).values)); f = io.BytesIO(); T.write(f, format="votable")
        for k in range(6):
            try: r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", UPLOAD="u,param:t", QUERY="select u.k, u.ra as r0, u.dec as d0, p.ra, p.dec, p.j_m, p.h_m, p.k_m, p.k_msigcom, p.ph_qual, p.cc_flg from fp_psc as p, TAP_UPLOAD.u as u where contains(point('ICRS',p.ra,p.dec),circle('ICRS',u.ra,u.dec,0.0008))=1"), files={"t": ("t.vot", f.getvalue())}, timeout=600); z = pd.read_csv(io.StringIO(r.text), dtype=dict(cc_flg=str)); z["source_id"] = q.source_id.values[z.k.values]; break
            except Exception: time.sleep(10)
        else: raise SystemExit("2MASS query failed")
        R.append(z)
    z = pd.concat(R); z["sep"] = 3600 * np.hypot((z.ra - z.r0) * np.cos(np.radians(z.dec)), z.dec - z.d0); z = z.sort_values("sep").drop_duplicates("source_id"); return z[(z.sep < 1) & (z.cc_flg.str.zfill(3) == "000") & (z.ph_qual == "AAA") & (z.k_msigcom < .06)][["source_id", "j_m", "h_m", "k_m"]]
# ---------------------------------------------------------------- light of the white dwarf
def poly(G, BP, RP, J, H_, K, plx): x = np.c_[RP - K - 3, (J - K - .85) * 5, (H_ - K - .23) * 10, K + 5 * np.log10(plx) - 16]; one = np.ones(len(x)); c = [one]; [c.append(np.prod(x[:, list(t)], 1)) for n in (1, 2, 3) for t in __import__("itertools").combinations_with_replacement(range(4), n)]; return np.stack(c, 1)
def robust(X, y):
    k = np.ones(len(y), bool)
    for _ in range(6): b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; k = np.abs(r) < 2.5 * 1.4826 * np.median(np.abs(r[k]))
    return b
def ordinary(n, g): x = np.where(g.random(n) < .85, g.normal(.60, .045, n), .62 + g.exponential(.12, n)); b = (x < .53) | (x > 1.2); x[b] = np.clip(g.normal(.61, .035, b.sum()), .531, 1.2); return x
def landing(d, res, kind, g, n=150000):
    """share of companions of true kind (cut, ordinary) that arrive in the cut and in the ordinary window"""
    from scipy.interpolate import RegularGridInterpolator as RG
    c = pd.read_csv(H + "/cooling.csv.gz"); ms, la = np.unique(c.mass), np.unique(c.log_age); W = RG((ms, la), c[["G", "BP", "RP"]].values.reshape(len(ms), len(la), 3)); z = d.sample(n, replace=True, random_state=1); m = g.uniform(.30, .47, n) if kind == "cut" else ordinary(n, g); F = W(np.c_[m, np.log10(np.clip(9e9 * g.random(n), 4e6, None))]); f = 10**(-.4 * (F - np.c_[z.phot_g_mean_mag, z.phot_bp_mean_mag, z.phot_rp_mean_mag] - 5 * np.log10(z.parallax.values)[:, None] + 10)); M = z.m1.values * np.exp(.03 * g.normal(size=n)); two = g.random(n) < .05; M = np.where(two, M * (.93 + .8 * g.uniform(.3, 1, n)), M)
    p = np.abs(m / (m + M) - f[:, 0] / (1 + f[:, 0])) * (m + M)**(1 / 3); scale = z.parallax.values * z.P.values**(2 / 3); p = p + z.a0.values / z.significance.values * g.normal(size=n) / scale; o = dark(p, z.m1.values); ok = g.choice(res, n) - 2.5 * np.log10((1 + f[:, 1]) / (1 + f[:, 2])) > -.10; return ((o > edge(z.m1.values)) & (o < .47) & ok).mean(), ((o > .52) & (o < .75) & ok).mean()
def share(c, n, L, g): x = np.linalg.solve(L, np.stack([g.gamma(c + .5, 1, 200000), g.gamma(n + .5, 1, 200000)])); f = x[0].clip(0) / (x[0].clip(0) + x[1]); y = np.linalg.solve(L, [c, n]); return max(y[0], 0) / (max(y[0], 0) + y[1]), *np.percentile(f, [2.5, 97.5, 95])
# ---------------------------------------------------------------- expected share
BINS = ((.3, 1), (1, 2), (2, 3), (3, 5.5), (.3, 5.5))
def expected(feh, g, n=3000000):
    """births after Moe & Di Stefano (2017), constant star formation for 10 Gyr, first giants leave their core of that moment"""
    t = pd.read_csv(H + "/mist_giants.csv"); t = t[t.feh == feh]; m1 = (.9**-1.35 + g.random(n) * (6**-1.35 - .9**-1.35))**(-1 / 1.35); m2 = g.uniform(.30, .48, n); lp = g.uniform(.5, 5.5, n); L = np.log10(m1); q = m2 / m1; f1, f2, f3 = .02 + .04 * L + .07 * L**2, .039 + .07 * L + .01 * L**2, .078 - .05 * L + .04 * L**2; f = np.select([lp < 1, lp < 2, lp < 3.4], [f1, f1 + (lp - 1) * (f2 - f1 - .0126), f2 + .018 * (lp - 2.7)], f2 + .0126 + (lp - 3.4) / 2.1 * (f3 - f2 - .0126)); s = np.clip((L - np.log10(1.1)) / np.log10(3.5 / 1.1), 0, 1); a = .3 + s * (np.interp(lp, [1, 3, 5.5], [.2, .1, -.5]) - .3); b = -.5 + s * (np.interp(lp, [1, 4.5, 5.5], [-.5, -1.2, -1.5]) + .5); w = f * np.where(q > .3, q**b, .3**(b - a) * q**a) * (b + 1) / (1 - .3**(b + 1)) / m1
    I = lambda c: np.interp(m1, t.mass, t[c]); w = w * np.clip(10 - np.exp(np.interp(m1, t.mass, np.log(t.lifetime_gyr))), 0, None); A = ((10**lp / YR)**2 * (m1 + m2))**(1 / 3); RL = 215.03 * A * eggleton(m1 / m2); r1, r2 = I("r_first"), I("r_second"); mc = np.linspace(.16, .47, 300); rc = (5500 if feh == 0 else 4400) * mc**4.5 / (1 + 4 * mc**4) + .5; first, second = (RL > 8) & (RL < r1), (RL >= r1) & (RL < r2); m = np.where(first, np.where(m1 < 2.1, np.interp(RL, rc, mc), np.interp(m1, [2.1, 3, 4, 6], [.33, .42, .56, .9])), np.where(second, np.maximum(I("wd_mass") - .06 * np.clip(np.log(r2 / RL), 0, 1), .5), I("wd_mass"))); touch = first | second; wide = A * (m1 + m2) / (m + m2); P = lambda x: (x**3 / (m + m2))**.5; qi, qf = m1 / m2, m / m2
    O = {"orbit kept": A, "matter leaves from the red dwarf": np.where(touch, A * (qi / qf)**2 * (1 + qi) / (1 + qf) * np.exp(2 * (qf - qi)), wide), "matter leaves from the giant": wide, "giant fills its lobe to the end": np.where(touch, RL / 215.03 / eggleton(m / m2), wide)}; O.update({f"orbit shrunk to {x}": np.where(touch, x * A, wide) for x in (.5, .4, .35, .3)}); keep = RL > 8; R = {}
    for k, x in O.items():
        p = P(x); R[k] = [];
        for lo, hi in BINS: j = keep & (p > lo) & (p < hi); c, o = w[j & (m > .30) & (m < .47)].sum(), w[j & (m > .52) & (m < .75)].sum(); R[k].append(round(float(c / (c + o)), 2) if c + o else None)
    # published limit for calm transfer: Temmink et al. 2023, CDS table B.2, smallest accretor / donor mass against donor mass and radius; first-time giants below it leave the range
    T = {k: x.sort_values("log_radius") for k, x in pd.read_csv(H + "/temmink_2023_limits.csv").groupby("donor_mass")}; ms = np.array(sorted(T)); lr = np.log10(np.maximum(RL, 1.)); V = np.array([np.interp(lr, T[k].log_radius, T[k].critical_accretor_over_donor) for k in ms]); j = np.clip(np.searchsorted(ms, m1) - 1, 0, len(ms) - 2); f = np.clip((m1 - ms[j]) / (ms[j + 1] - ms[j]), 0, 1); i = np.arange(n); calm = q > V[j, i] * (1 - f) + V[j + 1, i] * f; stay = ~first | calm
    for k, name in (("giant fills its lobe to the end", "Temmink 2023 limit, lobe filled"), ("matter leaves from the red dwarf", "Temmink 2023, loss from red dwarf")):
        p = P(O[k]); R[name] = []
        for lo, hi in BINS: j = keep & stay & (p > lo) & (p < hi); c, o = w[j & (m > .30) & (m < .47)].sum(), w[j & (m > .52) & (m < .75)].sum(); R[name].append(round(float(c / (c + o)), 2) if c + o else None)
    print(f"  [Fe/H] {feh}: share of first-time giants above the limit of Temmink et al. 2023: {w[first & calm].sum() / w[first].sum():.3f}")
    c, o = w[first & (m > .30) & (m < .47)].sum(), w[second].sum(); return R, c / (c + o)
if __name__ == "__main__":
    t0 = time.time(); NP = int(sys.argv[1]) if len(sys.argv) > 1 else 3; g = np.random.default_rng(1)
    with mp.get_context("spawn").Pool(NP) as p: o = pd.concat(p.imap_unordered(many, cut(orbits, files("Non-single_stars/NssTwoBodyOrbit"))), ignore_index=True)
    o = o[o.solution_type.isin(["Orbital", "AstroSpectroSB1"])].drop_duplicates("source_id")      # the main solution; about 94,000 stars also have an alternative row
    o["P"] = o.period / YR; o["pull"] = o.a0 / o.parallax / o.P**(2 / 3); print(f"orbits with P 0.3 to 5.5 yr and a parallax better than 1/30: {len(o)}  ({time.time() - t0:.0f} s)", flush=True); o = o[o.pull.between(.30, .85)]      # beside a red dwarf of 0.30 to 0.48 every companion of 0.30 to 0.75 pulls this much
    with mp.get_context("spawn").Pool(NP, initializer=init, initargs=(np.unique(o.source_id.values),)) as p: G = pd.concat(p.imap_unordered(many, cut(light, files("GaiaSource"))), ignore_index=True)
    d = o.merge(G, on="source_id"); d = d[(d.phot_g_mean_mag + 5 * np.log10(d.parallax) - 10).between(8.3, 12.6)].dropna(subset=["phot_bp_mean_mag", "phot_rp_mean_mag"]); print(f"strong pulls: {len(o)}, of them beside red dwarfs: {len(d)}  ({time.time() - t0:.0f} s)", flush=True); d = d.merge(twomass(d), on="source_id"); d["m1"] = host((d.k_m + 5 * np.log10(d.parallax) - 10).values); d = d[d.m1.between(.30, .48)].copy(); d["m2"] = dark(d.pull.values, d.m1.values); A = lambda m, M: m / (m + M)**(2 / 3); d["S38"] = d.significance * A(.38, d.m1) / d.pull; d = d[d.S38 > 20]
    q = pd.read_csv(H + "/quiet_red_dwarfs.csv.gz"); X = poly(*(q[c].values for c in ("G", "BP", "RP", "J", "H", "K", "parallax"))); y = (q.BP - q.RP).values; b = robust(X, y); mq = host((q.K + 5 * np.log10(q.parallax) - 10).values); res = (y - X @ b)[(mq > .30) & (mq < .48)]; d["blue"] = (d.phot_bp_mean_mag - d.phot_rp_mean_mag).values - poly(d.phot_g_mean_mag.values, d.phot_bp_mean_mag.values, d.phot_rp_mean_mag.values, d.j_m.values, d.h_m.values, d.k_m.values, d.parallax.values) @ b
    k = d[d.blue > -.10]; L = np.array([landing(k, res, x, g) for x in ("cut", "ordinary")]).T; print(f"\nhosts 0.30 to 0.48, S38 > 20. Landing chances: cut -> cut {L[0,0]:.3f}, cut -> ordinary {L[1,0]:.4f}, ordinary -> cut {L[0,1]:.4f}, ordinary -> ordinary {L[1,1]:.3f}"); print("period [yr]   0.30-0.47  0.47-0.52  0.52-0.75   true share (95% range), 95% upper limit")
    for lo, hi in BINS: x = k[k.P.between(lo, hi)]; c = ((x.m2 > edge(x.m1.values)) & (x.m2 < .47)).sum(); n = x.m2.between(.52, .75).sum(); s = share(c, n, L, g); print(f"{lo:4} to {hi:4}   {c:6d} {x.m2.between(.47, .52).sum():10d} {n:10d}      {s[0]:.3f} ({s[1]:.3f} to {s[2]:.3f}), < {s[3]:.3f}")
    print("below 0.36:", ((k.m2 > edge(k.m1.values)) & (k.m2 < .36)).sum(), "| median mass of 0.50 to 0.70:", round(k.m2[k.m2.between(.50, .70)].median(), 3), "| round orbits (e < 0.1):", round((k.eccentricity[k.m2.between(.52, .75)] < .1).mean(), 2)); r = pd.read_csv(H + "/own_orbits.csv"); print("own orbit fits, companion mass minus the one from DR4: largest difference", (r.m2_own - r.m2_dr4).abs().groupby(r.kind).max().round(3).to_dict())
    for feh in (0., -.5):
        R, birth = expected(feh, g); print(f"\nEXPECTED share of 0.30-0.47, [Fe/H] {feh}: at birth {birth:.2f}; by period {BINS}")
        for a, v in R.items(): print(f"  {a:34s}", v)
    from scipy.stats import fisher_exact; x = k; c = ((x.m2 > edge(x.m1.values)) & (x.m2 < .47)).sum(); n = x.m2.between(.52, .75).sum(); print("\nclose pairs (Zorotovic et al. 2010, red dwarfs 0.28 to 0.50): 8 below 0.47 and 16 of 0.52 to 0.75; chance to differ this much from 1 au by luck: %.1e" % fisher_exact([[8, 16], [c, n]])[1]); print(f"{time.time() - t0:.0f} s")
