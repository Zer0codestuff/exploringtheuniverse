"""Re-derives the numbers of this node from public archives (needs numpy, scipy, pandas, astropy, requests). Downloads: Gaia DR4 epoch images (DataLink), 42 Hubble frames of programme 17455 (MAST, 430 MB), VLBA visibilities and the Radio Fundamental Catalogue (astrogeo.org), two DESI DR1 spectra, one BOSS spectrum, neighbours in Gaia DR4."""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import io, time, requests, numpy as np, pandas as pd, warnings; warnings.simplefilter("ignore"); np.set_printoptions(precision=3, suppress=True); BAD = []
import gaia_images as G, hubble_images as U, vlba as R, star as D
def check(name, value, ref, tol):
    ok = value is not None and abs(value - ref) <= tol; BAD.extend([] if ok else [name]); print(f"   {'ok ' if ok else 'NOT'} {name}: {value if value is None else round(float(value), 3)} (node: {ref:.4g}, tolerance {tol:.2g})", flush=True)
def neighbours(sid, R=450):
    c = 2 ** 35; q = f"select source_id, ra, dec, phot_g_mean_mag as g from gaiadr4.gaia_source where source_id between {sid // c * c} and {sid // c * c + c - 1}"      # the 51 arcsec cell of the source
    for k in range(8):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"): break
        except requests.RequestException: pass
        time.sleep(min(120, 5 * 2 ** k))
    else: raise RuntimeError("the Gaia archive does not answer")
    d = pd.read_csv(io.StringIO(r.text)); o = d[d.source_id == sid]
    if not len(o): return None
    o = o.iloc[0]; x, y = (d.ra - o.ra) * 3.6e6 * np.cos(np.radians(o.dec)), (d.dec - o.dec) * 3.6e6; d["sep"], d["pa"] = np.hypot(x, y), np.degrees(np.arctan2(x, y)) % 360; return d[(d.source_id != sid) & (d.sep < R)]
F = {"J1600+3448": (1371983223459206016, "3l ec ed ee ef eg eh"), "J0111+1713": (2784185886475192192, "17 rg rh ri rj rk rm"), "J0937+3550": (798048633481992832, "85 eb ec ed ee ef eg"), "J0032+1624": (2780924361325617920, "12 co cp cq cr cs ct"), "J1718+3818": (1340677790956163968, "3q lm lq me mf mg mh"), "J2308-0102": (2650574195540406784, "4u ia ib ic id ie if"), "J0123+3435": (320341235284526848, "20 d2 d4 d5 d6 d7 d8")}
E = {"J1600+3448": (70.1, 333.0, 68.6, 335.1, .33, .33), "J0111+1713": (218.7, 260.5, 216.6, 260.1, .173, .175), "J0937+3550": (221.7, 94.3, 222.7, 94.1, .50, .44), "J0032+1624": (256.5, 314.5, 256.9, 314.3, .40, .47), "J1718+3818": (321.3, 254.3, 319.8, 254.3, .08, .07)}
print("1. GAIA EPOCH IMAGES AND HUBBLE: five pairs and two single quasars"); P = {}
for n, (sid, o) in F.items():
    q = G.Src(G.read(sid), G.T); g = q.fit(q.th); k, *x = o.split(); h = U.measure([f"if8a{k}{i}q" for i in x]); P[n] = g, h; print(f"{n}: Gaia two points instead of one, gain {g['pair']:.0f} (blur {g['blur']:.0f}); Hubble gain {h['d2']:.0f}, chi2 {h['chi1']:.2f} -> {h['chi2']:.2f}")
    if n not in E: check("Gaia gain of a single quasar below 150", g["pair"], 0, 150); check("Hubble gain of a single quasar below 1500", h["d2"], 0, 1500); continue
    e = E[n]; near = min(3.5, .03 * e[0] + 1.5); check("separation, Gaia (mas)", g["sep"], e[0], near); check("direction, Gaia (deg)", g["pa"], e[1], 3 if e[0] < 100 else .7); check("separation, Hubble (mas)", h["sep"], e[2], 1.5); check("direction, Hubble (deg)", h["pa"], e[3], 1.2 if e[0] < 100 else .5); check("share of B, F475W", h["q475"], e[4], .02); check("share of B, F625W", h["q625"], e[5], .02)
print("2. TABLE OF ALL 144 TARGETS (data/hubble_gaia_table.csv)")
t = pd.read_csv(G.HERE + "/data/hubble_gaia_table.csv"); has = t.gaia_pair_gain.notna(); rule = has & (t.gaia_pair_gain > 150) & (t.gaia_pair_gain - t.gaia_blur_gain > 50) & (t.gaia_reduced_chi2 < 2) & (t.gaia_share > .03) & (t.gaia_sep_mas < 450); hp = (t.hubble_gain > 1500) & (t[["hubble_share_F475W", "hubble_share_F625W"]].mean(axis=1) > .03)
check("targets", len(t), 144, 0); check("with Gaia images", has.sum(), 135, 0); check("single in Hubble, with Gaia images", (has & ~hp).sum(), 123, 0); check("false pairs among them", (rule & ~hp).sum(), 0, 0); check("pairs found by both", (rule & hp).sum(), 8, 0); print(f"   95% limit on the false alarm rate: {1 - .05 ** (1 / 123):.3f}")
print("3. J1600+3448: how Gaia's two points move, and is B a star?")
def scene(n): g = P[n][0]; a = np.radians(g["pa"]); return G.report(F[n][0], g["sep"] * np.sin(a), g["sep"] * np.cos(a), g["f"])
def star(name, hp, tid, rB, V):
    d = D.spectrum(hp, tid); O = []
    for k in "GK": b = D.test(d, rB, k, V); O.append(b); print(f"   {name}: light of a {k} star (1 = as bright as B) at {list(V)} km/s: {b[:, 0]} +- {b[0, 1]:.2f}")
    return O
b = star("J1600+3448", 9748, 39632976710992794, 21.15, range(-600, 601, 100)); check("largest star fraction, G or K, any velocity", max(x[:, 0].max() for x in b), .2, .2)
print("4. J0111+1713: lens, star or second quasar?")
o, S = scene("J0111+1713"); L = S.lc; print(f"   Gaia light curves: A varies by {o['rmsA']:.2f}, B by {o['rmsB']:.2f} (rms)"); check("chi2 of a constant ratio", o["chiR"], 14.0, 2.5); check("correlation of A and B", np.corrcoef(L.F1, L.F2)[0, 1], -.15, .12)
ra, de, ea, ed = R.position("J0111+1713"); r0, d0 = 17.810063553336203, 17.224607041186946; v = np.array([(ra - r0) * 3.6e6 * np.cos(np.radians(d0)), (de - d0) * 3.6e6]); A, B = S.p[:2], S.p[4:6]; print("   VLBI minus A", v - A, "minus B", v - B, "mas"); check("VLBI minus A, east (mas)", (v - A)[0], .5, 1.); check("VLBI minus A, north (mas)", (v - A)[1], .3, 1.2)
for band, lim, f0 in (("C", .015, 46.3), ("X", .025, 39.8)): s, b, z, l, inj = R.second_core(band, *(B - A)); print(f"   VLBA {band}: core {s:.1f} mJy; at B {b:.2f} mJy, at 30 other places at most {z.max():.2f}; a core of 0.2 is recovered as {inj:.3f}"); check("core (mJy)", s, f0, 1.5); check("95% limit on B / A", l, lim, .011)
h = P["J0111+1713"][1]; a = np.radians(h["pa"]); m = (h["sep"] * np.array([np.sin(a), np.cos(a)]) - (B - A)) / 6.97; print("   motion of B against A, 2017.5 to 2024.5 (mas/yr):", m); check("motion (mas/yr)", np.hypot(*m), .39, .3)
print("   Star of B's brightness in the spectra above 4700 A, against other quasars of z 2.0 to 2.4 that got such a star (data/star_controls.csv.gz)"); C = pd.read_csv(D.HERE + "/data/star_controls.csv.gz"); V = np.arange(-600, 601, 25); sp = {"DESI": D.spectrum(19782, 39628196005544736), "BOSS": D.boss(5139, 55866, 518)}
for k, w in (("G", .024), ("K", .009)):
    H = []
    for n in sp: b = D.test(sp[n], 21.37, k, V, lo=4700.); c = C[(C.telescope == n) & (C.star == k)][[f"b{v}" for v in V]].values; H.append((c + 1 <= b[:, 0].round(2)).mean(0)); j = list(V).index(375); print(f"   {n}, {k} star: at +375 km/s {b[j, 0]:.2f} +- {b[j, 1]:.2f} of B; a real star gives so little in {H[-1][j]:.3f} of {len(c)} controls; blue and red together {D.test(sp[n], 21.37, k, [375])[0, 0]:.2f}")
    check(f"chance to miss a {k} star at the worst velocity, better of the two spectra", np.minimum(*H).max(), w, .008)
print("5. HOW MANY SOURCES DOES DR4 LIST? (neighbours within 0.45 arcsec in gaia_source)")
for n, (sid, o) in F.items():
    d = neighbours(sid); t = {"J0111+1713": 1, "J0032+1624": 1, "J1718+3818": 1}.get(n, 0); print(f"   {n}:", "not in gaia_source, only in all_source_astrometry" if d is None else "; ".join(f"{r.source_id}, G {r.g:.2f}, {r.sep:.0f} mas at {r.pa:.0f} deg" for r in d.itertuples()) or "single"); check(f"{n}: other sources", 0 if d is None else len(d), t, 0); check(f"{n}: in gaia_source", d is not None, n != "J0937+3550", 0)
print("ALL CHECKS PASSED" if not BAD else f"FAILED: {BAD}"); sys.exit(bool(BAD))
