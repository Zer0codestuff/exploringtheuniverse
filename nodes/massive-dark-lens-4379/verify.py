"""Gaia DR4 4379409552792501376: every headline number from public data (numpy, scipy, pandas, dynesty, requests; about 15 minutes on one core). Own code, independent of the search pipeline.
Downloaded at run time: Gaia DR4 epoch astrometry and epoch photometry (ESA DataLink), ZTF light curves of the star and its comparison stars (SNAD copy of the public ZTF archive).
In data/: asassn.csv.gz (ASAS-SN Sky Patrol V3 nightly differential magnitudes of the star and comparison stars; the public service allows a limited number of requests a day), other.csv (SkyMapper DR4 and NEOWISE visits),
comparison.csv (positions and colours of comparison stars), photometry.csv (catalogue magnitudes outside the event), models.npz (Castelli and Kurucz 2004 fluxes through SVO filter curves, made by models.py), dwarfs.csv (Pecaut and Mamajek main sequence),
similar.csv (stars of like colour and brightness, for the drift test).
Step 7 (injection.py) puts lighter lenses into the data and counts how often they look as heavy as this one, then lets the star drift slowly in brightness.
verify.py [fast]   fast: smaller sampler and fewer injections, for a quick look"""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys, io, json, time, zipfile, requests, numpy as np, pandas as pd, dynesty
from concurrent.futures import ThreadPoolExecutor
from scipy.optimize import least_squares
from scipy.interpolate import RegularGridInterpolator as RGI
S_ID, RA, DE = 4379409552792501376, 253.64525501, -1.22838555; H = os.path.dirname(os.path.abspath(__file__)); DAT = H + "/data/"; RAW = H + "/cache/"; os.makedirs(RAW, exist_ok=True); FAST = "fast" in sys.argv; KAP = 8.144
qs = lambda x, w=None, p=(.5, .16, .84, .025, .975): np.interp(p, (np.cumsum((np.ones(len(x)) if w is None else w)[np.argsort(x)]) / (len(x) if w is None else w.sum())), np.sort(x))
fmt = lambda v, d=2: "%.*f (%.*f to %.*f; 95%% %.*f to %.*f)" % sum(((d, x) for x in v), ())
# ---------- data ----------
def datalink(kind):
    f = f"{RAW}{kind}.csv"
    for i in range(6):
        if os.path.exists(f): return pd.read_csv(f, low_memory=False)
        try: z = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(S_ID), RETRIEVAL_TYPE=kind, DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content)); open(f, "wb").write(z.read(next(n for n in z.namelist() if n.endswith(".csv"))))
        except (requests.RequestException, zipfile.BadZipFile): time.sleep(5 * 2 ** i)
    raise SystemExit("Gaia archive does not answer")
arr = lambda s: np.array([np.nan if v.strip().lower() in ("nan", "null", "") else float(v) for v in str(s).strip("()[] ").split(",")]); YR = 365.25 * 86400e9
def sun(t):
    """Parallax factors (east, north) from the low-precision solar position; t in Julian years from J2017.5."""
    d = t * 365.25 + 6392.875; M = np.radians(357.528 + .9856003 * d); l = np.radians(280.460 + .9856474 * d) + np.radians(1.915) * np.sin(M) + np.radians(.02) * np.sin(2 * M); R = 1.00014 - .01671 * np.cos(M) - .00014 * np.cos(2 * M); o = np.radians(23.4393); X, Y, Z = R * np.cos(l), R * np.sin(l) * np.cos(o), R * np.sin(l) * np.sin(o); a, b = np.radians(RA), np.radians(DE); return -X * np.sin(a) + Y * np.cos(a), -X * np.sin(b) * np.cos(a) - Y * np.sin(b) * np.sin(a) + Z * np.cos(b)
def positions():
    R, bad = [], set()
    for r in datalink("EPOCH_ASTROMETRY").itertuples():
        if str(r.multipeak).lower() == "true" or str(r.blended).lower() == "true": bad.add(int(r.transit_id)); continue
        if (int(r.transit_proc_flags) >> 15) & 1 or not np.isfinite(r.obs_time_bary_corr): continue
        w, e, h, T = arr(r.centroid_pos_al), arr(r.centroid_pos_error_al), arr(r.scan_pos_angle), arr(r.obs_time_tcb); fl = np.nan_to_num(arr(r.ccd_proc_flags), nan=32).astype(int); k = np.isfinite(w * e * h * T) & (e > 0) & ((fl & (32 | 1024)) == 0) & np.isin(fl & 15, (0, 4, 9)); k[0] = False          # first entry: SkyMapper CCD, unreliable
        if k.sum() < 3: continue
        w, e, h, T = w[k], e[k], np.radians(h[k]), T[k]; m = np.median(w); g = np.abs(w - m) < 4 * np.maximum(1.4826 * np.median(np.abs(w - m)), e); W = e[g] ** -2.; wb = np.average(w[g], weights=W); c = max(np.sum((w[g] - wb) ** 2 * W) / max(g.sum() - 1, 1), 1); R.append(((np.average(T[g], weights=W) + r.obs_time_bary_corr) / YR - 7.5, np.arctan2(np.sin(h[g]).mean(), np.cos(h[g]).mean()), wb, c / W.sum() + .06 ** 2, r.parallax_factor_al))
    d = np.array(sorted(R)); v = np.zeros(len(d), int); f = 0
    for i in range(1, len(d)): v[i] = v[i - 1] + (d[i, 0] - d[i - 1, 0] > .004 or abs((d[i, 1] - d[f, 1] + np.pi) % (2 * np.pi) - np.pi) > .07); f = i if v[i] != v[i - 1] else f
    W = 1 / d[:, 3]; s = np.bincount(v, W); g = lambda x: np.bincount(v, W * x) / s; th = np.arctan2(g(np.sin(d[:, 1])), g(np.cos(d[:, 1]))); return dict(n=len(d), t=g(d[:, 0]), S=np.sin(th), C=np.cos(th), w=g(d[:, 2]), e=s ** -.5, F=g(d[:, 4])), bad
A_, bad = positions(); A_["E"], A_["N"] = sun(A_["t"]); X5 = np.column_stack([A_["S"], A_["C"], A_["F"], A_["t"] * A_["S"], A_["t"] * A_["C"]])
p = datalink("EPOCH_PHOTOMETRY"); p = p[~p.transit_id.isin(bad)]; num = lambda c: pd.to_numeric(p[c], errors="coerce").values; tg = num("g_obs_time"); tg = tg / 365.25 - 7.5 if np.nanmedian(tg) < 1e5 else tg / YR - 7.5; mg, eg = 1e3 * num("g_mag"), 1085.7 / num("g_flux_over_error"); k = np.isfinite(tg * mg * eg); tg, mg, eg = tg[k], mg[k], np.hypot(eg[k], 3.)
# ---------- lens ----------
def u(q, t, E, N): x = (t - q[0]) / np.exp(q[1]); P = np.hypot(q[3], q[4]) + 1e-12; h = np.arctan2(q[3], q[4]); s, c = np.sin(h), np.cos(h); return x * s + q[2] * c - P * E, x * c - q[2] * s - P * N       # source minus lens in Einstein radii; q = t0, ln tE, u0, parallax vector (east, north)
def dm(q, t, P): x, y = u(q, t, *P); z = x * x + y * y; return 2500 * np.log10((z + 2) / np.sqrt(z * (z + 4)))
def lin(cols=(), e=None): e = A_["e"] if e is None else e; X = np.column_stack([X5, *cols]) / e[:, None]; b = np.linalg.lstsq(X, A_["w"] / e, rcond=None)[0]; return A_["w"] / e - X @ b, b, X
def shift(q): x, y = u(q, A_["t"], A_["E"], A_["N"]); return (A_["S"] * x + A_["C"] * y) / (x * x + y * y + 2)
Pg = sun(tg)
def light(q): y = mg + dm(q, tg, Pg); return (y - np.average(y, weights=eg ** -2)) / eg
def pos(q): r, b, _ = lin([shift(q)]); return r if b[-1] > 0 else lin()[0]
LO, HI = [-2.9, np.log(.02), -4, -1.5, -1.5], [2.5, np.log(1.5), 4, 1.5, 1.5]
def best(f, t0s, n=1):
    z = []
    for t0 in t0s:
        for lt in (.1, .22):
            for u0 in (1, -1, .3, -.3):
                for h in (0, 1.57, 3.14, 4.71):
                    try: z.append(least_squares(f, [t0, np.log(lt), u0, .1 * np.sin(h), .1 * np.cos(h)], bounds=(LO, HI), x_scale=[.02, .1, .1, .1, .1], loss="soft_l1", max_nfev=100))
                    except np.linalg.LinAlgError: pass
    return min(z, key=lambda r: r.cost)
def ztf():
    """Nightly offsets of the star from the median comparison star, with the archive's colour term; level of each field and CCD from 2019.9 on."""
    C = pd.read_csv(DAT + "comparison.csv"); L = []
    def get(x):
        f = f"{RAW}ztf_{x.source_id}.json"
        for i in range(5):
            if os.path.exists(f): break
            try: r = requests.get("https://db.ztf.snad.space/api/v3/data/latest/circle/full/json", params=dict(ra=x.ra, dec=x.dec, radius_arcsec=1.5), timeout=90); r.raise_for_status(); r.json(); open(f, "w").write(r.text)
            except (requests.RequestException, ValueError): time.sleep(5 * 2 ** i)
        return x.source_id, json.load(open(f)) if os.path.exists(f) else {}
    with ThreadPoolExecutor(3) as ex:
        for s, js in ex.map(get, C.itertuples()):
            for v in js.values():
                d = pd.DataFrame(v["lc"])
                if len(d) > 20: L.append(d.assign(sid=s, cam=v["meta"]["fieldid"] * 100 + v["meta"]["rcid"], f=v["meta"]["filter"]))
    d = pd.concat(L); d = d[d.f.isin(["zg", "zr"])]; m = d.groupby(["sid", "f"]).mag.median().unstack(); gr = m.zg - m.zr; d["m"] = 1e3 * (d.mag + d.clrcoeff * d.sid.map(gr)); d["t"] = (d.mjd - 57936.375) / 365.25; key = ["sid", "cam", "f"]; d = d.merge(d[d.t > 2.4].groupby(key).m.median().rename("m0"), left_on=key, right_index=True); d["y"] = d.m0 - d.m
    c = d[d.sid != S_ID].groupby(["cam", "f", "mjd"]).y.agg(["median", "size"]); o = d.merge(c[c["size"] >= 8], left_on=["cam", "f", "mjd"], right_index=True); o["y"] -= o["median"]; print("ZTF: g - r of the star %.2f, median comparison star %.2f; %d comparison stars" % (gr[S_ID], gr.drop(S_ID).median(), len(gr) - 1)); return o
def tail(o, s):
    x = o[o.sid == s]; r = []
    for f in ("zg", "zr"):
        z = x[x.f == f]; sc = 1.4826 * np.median(np.abs(z.y[z.t > 2.4])); z = z[(z.t < 2.4) & (np.abs(z.y) < 200)]
        for _, a in z.groupby(np.round(z.t * 12)): r.append((a.t.mean(), a.y.median(), 1.25 * sc / len(a) ** .5, f == "zg"))
    return np.array(r)
if __name__ == "__main__":
    J = best(lambda q: np.r_[pos(q), light(q)], (.1, .3)); q = J.x; A_["e"] = A_["e"] * np.sqrt((pos(q) ** 2).sum() / (len(A_["t"]) - 6)); ok = np.abs(light(q)) < 5 * max(1, np.std(light(q))); tg, mg, eg = tg[ok], mg[ok], eg[ok]; Pg = sun(tg); J = best(lambda q: np.r_[pos(q), light(q)], (q[0],)); q = J.x; eg = eg * np.sqrt((light(q) ** 2).sum() / (len(tg) - 6)); r, b, X = lin([shift(q)]); er = np.linalg.inv(X.T @ X)[-1, -1] ** .5; mod = dm(q, A_["t"], (A_["E"], A_["N"])); nb = lin([mod * A_["S"], mod * A_["C"]])[0]
    print("1. GAIA: %d transits in %d visits, %d G points; errors scaled so that the best lens has reduced chi2 = 1" % (A_["n"], len(A_["t"]), len(tg)))
    print("   positions chi2: star alone %.0f, neighbour that brightens %.0f, lens %.0f; theta_E %.2f +- %.2f mas; t0 %.3f, tE %.0f d, |u0| %.2f, peak %.2f mag" % ((lin()[0] ** 2).sum(), (nb ** 2).sum(), (r ** 2).sum(), b[-1], er, 2017.5 + q[0], 365.25 * np.exp(q[1]), abs(q[2]), dm(q, np.linspace(0, .5, 2000), sun(np.linspace(0, .5, 2000))).max() / 1e3))
    pk = lambda q: 2017.5 + (T := np.linspace(-3, 2.6, 20000))[dm(q, T, sun(T)).argmax()]; a = best(pos, np.arange(-2.6, 2.4, .25)); l = best(light, (q[0] - .1, q[0] + .1)); print("   closest approach from the positions ALONE %.3f, from the light ALONE %.3f" % (pk(a.x), pk(l.x)))
    z = pd.read_csv(DAT + "asassn.csv.gz"); z = z[z.series == "ASAS-SN V"]; cam = pd.get_dummies(z.camera).values.astype(float); tt = z.t.values; F = 2500 * np.log10(1 + .9 * (10 ** (dm(q, tt, sun(tt)) / 2500) - 1)); W = np.sqrt(np.minimum(z.n.values, 4))
    def amp(y, F):
        k = np.isfinite(y) & (np.abs(y) < 700)
        for _ in range(6): c = np.linalg.lstsq((np.column_stack([-F, cam]) * W[:, None])[k], (y * W)[k], rcond=None)[0]; v = (y - np.column_stack([-F, cam]) @ c) * W; k = np.isfinite(y) & (np.abs(v) < 4 * 1.4826 * np.median(np.abs(v[k])))
        Y = (np.column_stack([-F, cam]) * W[:, None])[k]; return c[0], np.linalg.pinv(Y.T @ Y)[0, 0] ** .5 * v[k].std(), (np.minimum((v / 80) ** 2, 25)).sum()
    y = z.star.values.astype(float); c = [amp(z[k].values.astype(float), F)[0] for k in z if k[0] == "c" and k[1:].isdigit() and z[k].notna().mean() > .4]; v = amp(y, F); D = np.arange(-2, 2.01, .1); ch = [amp(y, 2500 * np.log10(1 + .9 * (10 ** (dm(np.r_[q[0] + d, q[1:]], tt, sun(tt)) / 2500) - 1)))[2] for d in D]
    print("2. ASAS-SN V, not used in the fit: brightening %.2f +- %.2f of the Gaia forecast; %d comparison stars between %.2f and %.2f; date preferred by ASAS-SN: forecast %+.1f yr" % (v[0], v[1], len(c), min(c), max(c), D[np.argmin(ch)]))
    o = ztf(); Q = tail(o, S_ID); SYS = 4.; Tt, Ty, Te, Tb = Q.T; PT = sun(Tt); first = Tt < 1.4; Ci = np.linalg.inv(np.diag(Te ** 2) + SYS ** 2 * (np.equal.outer(Tb, Tb) & np.equal.outer(first, first))); f_ = dm(q, Tt, PT); am = lambda y: (f_ @ Ci @ y / (f_ @ Ci @ f_)); sy = [am(np.interp(Tt, x[:, 0][i], x[:, 1][i])) for s in o.sid.unique() if s != S_ID and len(x := tail(o, s)) > 8 for i in [np.argsort(x[:, 0])]]
    print("   ZTF 2018 to 2019, not used so far: %.2f +- %.2f of the forecast; scatter of %d comparison stars %.2f" % (am(Ty), (f_ @ Ci @ f_) ** -.5, len(sy), np.std(sy)))
    O = pd.read_csv(DAT + "other.csv"); O = O[O.t.between(.1, 1.)]; w1 = O[(O.series == "NEOWISE W1") & O.t.between(.1, .3)]; sz = O[(O.series == "SkyMapper z") & O.t.between(.15, .25)]; print("   infrared: SkyMapper z %s mmag, forecast %s; NEOWISE W1 %s mmag, forecast %s" % tuple(np.round(v_, 0).tolist() for x in (sz, w1) for v_ in (-x.star.values, dm(q, x.t.values, sun(x.t.values)))))
    # ---------- mass ----------
    lo, hi = np.array([q[0] - .1, q[1] - .5, -2.5, -.8, -.8]), np.array([q[0] + .1, q[1] + .5, 2.5, .8, .8]); za, zt = tt, z.star.values.astype(float); vc = [cam[:, j] > 0 for j in range(cam.shape[1])]; sv = 1.4826 * np.median(np.abs(np.diff(zt[np.isfinite(zt)]))) / 1.414 / np.minimum(z.n.values, 4) ** .5; near = np.isfinite(zt) & (np.abs(zt) < 700); Ps = sun(za)
    def ll(x):
        r, b, X = lin([shift(x)]); iv = np.linalg.inv(X.T @ X)[-1, -1]; e = Ty - dm(x, Tt, PT); g_ = zt + 2500 * np.log10(1 + .95 * (10 ** (dm(x, za, Ps) / 2500) - 1)); s = 0
        for c_ in vc: k = c_ & near; s += (np.minimum(((g_[k] - np.average(g_[k], weights=sv[k] ** -2)) / sv[k]) ** 2, 16)).sum() if k.sum() > 5 else 0
        return -.5 * ((r ** 2).sum() + (light(x) ** 2).sum() + e @ Ci @ e + s) + .5 * np.log(iv) - (0 if b[-1] > 0 else 50) - np.log(np.hypot(x[3], x[4]) + 1e-4), np.array([b[-1], iv ** .5, b[2]])          # last term: flat prior on the length of the parallax vector
    sv = sv * max(1, np.sqrt(np.mean([np.minimum(((zt + dm(q, za, Ps))[c_ & near] - np.median((zt + dm(q, za, Ps))[c_ & near])) ** 2 / sv[c_ & near] ** 2, 16).mean() for c_ in vc if (c_ & near).sum() > 5])))
    n = dynesty.NestedSampler(ll, lambda v: lo + v * (hi - lo), 5, nlive=250 if FAST else 700, sample="rwalk", walks=30, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.2, print_progress=False); R = n.results; g = np.random.default_rng(2); pw = np.exp(R.logwt - R.logz[-1]); i = g.choice(len(pw), 40000, p=pw / pw.sum()); x = R.samples[i]; th = np.abs(R.blob[i, 0] + R.blob[i, 1] * g.normal(size=len(i))); pi = np.hypot(x[:, 3], x[:, 4]); M = th / KAP / pi; mu = th / np.exp(x[:, 1]); prel = th * pi
    print("3. ALL DATA: theta_E %s mas; relative motion %s mas/yr" % (fmt(qs(th)), fmt(qs(mu), 1))); h = np.histogram(pi, np.arange(0, .37, .04))[0]; print("   likelihood of the parallax piE, relative to its maximum:", "; ".join("piE %.2f (M %.1f): %.2f" % (.04 * j + .02, np.median(th) / KAP / (.04 * j + .02), v_ / h.max()) for j, v_ in enumerate(h)))
    print("   mass, flat prior on the length of piE: %s; P(M < 1.4) %.3f" % (fmt(qs(M)), (M < 1.4).mean())); print("   mass, flat prior on the vector piE:    %s; P(M < 1.4) %.3f" % (fmt(qs(M, pi)), pi[M < 1.4].sum() / pi.sum()))
    # ---------- Galactic prior and class of the lens ----------
    plx = np.clip(g.normal(.138, .034, len(M)), .02, None); D = 1000 / (prel + plx); a, dd = np.radians(RA), np.radians(DE); GA = np.array([[-.0548755604, -.8734370902, -.4838350155], [.4941094279, -.4448296300, .7469822445], [-.8676661490, -.1980763734, .4559837762]]); rh = GA @ [np.cos(dd) * np.cos(a), np.cos(dd) * np.sin(a), np.sin(dd)]; ea = GA @ [-np.sin(a), np.cos(a), 0]; no = GA @ [-np.sin(dd) * np.cos(a), -np.sin(dd) * np.sin(a), np.cos(dd)]
    P3 = D[:, None] * rh; Xg, Yg = P3[:, 0] - 8200, P3[:, 1]; Rg = np.hypot(Xg, Yg); zz = np.abs(P3[:, 2] + 20); me, mn = -5.694 - mu * x[:, 3] / pi, -3.129 - mu * x[:, 4] / pi; kk = 4.74 * D / 1000; rot = np.stack([Yg / Rg, -Xg / Rg, 0 * Xg], 1)
    def pm(kind, n=200000):
        wd = lambda: np.clip(g.normal(.62, .12, n), .4, 1.3); m = {"white dwarf": lambda: np.r_[np.clip(g.normal(.6, .07, int(.8 * n)), .4, 1.38), np.clip(g.normal(.8, .17, n - int(.8 * n)), .5, 1.38)], "pair of white dwarfs": lambda: wd() + wd(), "neutron star": lambda: np.clip(np.where(g.random(n) < .2, g.normal(1.8, .2, n), g.normal(1.35, .12, n)), 1.1, 2.3), "black hole": lambda: 5 * (1 - g.random(n) * (1 - 8 ** -1.3)) ** (-1 / 1.3)}[kind](); h, b_ = np.histogram(np.log(m), 80, density=True); return np.interp(np.log(M), .5 * (b_[1:] + b_[:-1]), h, 0, 0) / M
    wt = {}
    for kind, n0, sg, hz in (("white dwarf", 4.7e-3, 38, 300), ("pair of white dwarfs", 2.8e-4, 38, 300), ("neutron star", 1e-3, 200, 500), ("black hole", 1.7e-4, 60, 300)): V = 236. * (.7 if kind == "neutron star" else 1.) * rot - np.array([12.9, 245.6, 7.8]); q2 = (kk * me - V @ ea) ** 2 + (kk * mn - V @ no) ** 2; wt[kind] = pm(kind) * n0 * np.exp(-(Rg - 8200) / 2600) * (.9 * np.exp(-zz / hz) + .1 * np.exp(-zz / 900)) * D ** 4 * th * mu ** 3 * M * np.exp(-.5 * q2 / sg ** 2) / sg ** 2 * kk ** 2
    W = sum(wt.values()); print("4. GALACTIC PRIOR (densities and motions assumed, see content.md):", ", ".join("%s %.2f" % (k_, v_.sum() / W.sum()) for k_, v_ in wt.items())); print("   mass %s; P(M < 1.4) %.2f; distance pc %s" % (fmt(qs(M, W)), W[M < 1.4].sum() / W.sum(), fmt(qs(D, W), 0)))
    for lab, kb in (("black holes 3 times rarer", 1 / 3), ("black holes 3 times more common", 3.)): w2 = {k_: v_.sum() * (kb if k_ == "black hole" else 1) for k_, v_ in wt.items()}; print("   %s: black hole %.2f, neutron star %.2f, pair of white dwarfs %.2f" % (lab, *[w2[k_] / sum(w2.values()) for k_ in ("black hole", "neutron star", "pair of white dwarfs")]))
    # ---------- ordinary stars ----------
    P = pd.read_csv(DAT + "photometry.csv"); G_ = np.load(DAT + "models.npz"); f, e = P.flux.values, P.flux.values * P.err.values * .921; I = RGI((G_["Z"], np.log10(G_["TE"]), G_["LG"], G_["EB"]), np.log(G_["G"]), bounds_error=False, fill_value=None); star = lambda v_: np.exp(I((v_[0], v_[1], v_[2], v_[3]))); MS = pd.read_csv(DAT + "dwarfs.csv"); lb, ub = np.array([-2, np.log10(4000), 2.5, 0]), np.array([0, np.log10(19000), 5, .45])
    def sed(n_=0, m=0, D_=0, ex=1.):
        T = np.interp(m, MS.M, MS["T"]); s_ = min(T / 3500, 1) ** 4 * (np.interp(m, MS.M, MS.R) * 6.957e10 / (D_ * 3.0857e18 if D_ else 1)) ** 2 * n_
        def fun(v_): L = s_ * np.exp(I((0., np.log10(max(T, 3500)), 4.5, v_[3] * ex))) if n_ else 0 * f; m_ = star(v_); return (f - L - max(np.sum(m_ * (f - L) / e ** 2) / np.sum(m_ * m_ / e ** 2), 0) * m_) / e
        z_ = min((least_squares(fun, np.array([z0, np.log10(t_), 3.5, .15]), bounds=(lb, ub), x_scale=[.5, .03, .5, .05], diff_step=1e-3) for z0 in (-1.4, -.4) for t_ in (5500, 8000, 11000)), key=lambda r_: r_.cost); return 2 * z_.cost, z_.x
    c0, v0 = sed(); MM, DD = np.array([1., 1.2, 1.5, 2., 3., 5.]), np.geomspace(700, 5500, 7); print("5. ORDINARY STARS: %d bands from u to W2, outside the event. Source alone: chi2 %.1f, Teff %.0f K (hotter with more extinction)" % (len(f), c0, 10 ** v0[1])); j = g.choice(len(M), 4000)
    for n_ in (1, 2, 3): gd = np.array([[min(sed(n_, m / n_, D_, 1.)[0], sed(n_, m / n_, D_, 0.)[0]) - c0 for D_ in DD] for m in MM]); v_ = RGI((np.log(MM), np.log(DD)), gd)((np.log(np.clip(M[j], MM[0], MM[-1])), np.log(np.clip(D[j], DD[0], DD[-1])))); vG = np.interp(.01, np.cumsum(W[j][np.argsort(v_)]) / W[j].sum(), np.sort(v_)); print("   %d normal star%s: chi2 worse by %.0f (median); share of the posterior where it is worse by less than 16: %.4f (flat prior), %.5f (Galactic prior); 1%% point with the Galactic prior %.0f" % (n_, "s" * (n_ > 1), np.median(v_), (v_ < 16).mean(), W[j][v_ < 16].sum() / W[j].sum(), vG), flush=True)
    # ---------- where to look ----------
    print("6. LENS MINUS SOURCE on the sky (flat prior):")
    for y_ in range(2026, 2031): U = u(x.T, np.full(len(x), y_ - 2017.0), 0., 0.); dx, dy = -U[0] * th, -U[1] * th; c_ = np.arctan2(dx.mean(), dy.mean()); pa = np.degrees(c_ + (np.arctan2(dx, dy) - c_ + np.pi) % (2 * np.pi) - np.pi) % 360; print("   %.1f: separation %.0f (%.0f to %.0f) mas, position angle %.0f (%.0f to %.0f) deg" % (y_ + .5, *qs(np.hypot(dx, dy))[:3], *qs(pa)[:3]))
    import subprocess; sys.stdout.flush(); print("7. COULD IT BE A LIGHTER LENS?", flush=True); subprocess.run([sys.executable, "-W", "ignore", H + "/injection.py", "60" if FAST else "400", "2"], check=True)
