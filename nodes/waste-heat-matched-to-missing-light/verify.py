#!/usr/bin/env python3
"""Checks this node from public data (about 8 minutes). Option: --figure.
1 5000 random stars and all strong heat sources: Gaia and AllWISE are downloaded again, heat and temperature measured again and compared with stars.parquet.  2 artificial covers on these stars.
3 unrelated infrared sources beside the stars.  4 counts and limits from the full table.  5 colour of the missing light of the one star that passes.  6 dust between us and that star (3D map, Gaia stars around it) and the shape of its 22 micrometre source.  7 lithium and H-alpha of that star in two LAMOST spectra, against stars of the same temperature.
Not repeated: the brightness expected from each spectrum (column missing), which is derived in the node faint-nitrogen-rich-dwarfs."""
import os, sys, io, gzip, time, numpy as np, pandas as pd, requests
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/lib")
import heat as F
A = pd.read_parquet(HERE + "/stars.parquet"); M = np.load(HERE + "/lib/model.npz"); BAD = []; STAR = 4404112795931977984; rng = np.random.default_rng(int(time.time()) if "--random" in sys.argv else 3)
def check(n, ok, t=""): print(("ok    " if ok else "FAIL  ") + n, t, flush=True); BAD.append(n) if not ok else None
def post(u, **k):
    for t in range(7):
        try:
            r = requests.post(u, timeout=400, **k)
            if r.ok and ("source_id" in r.text[:300] or "|" in r.text): return r.text
            print("retry", r.status_code)
        except requests.RequestException as e: print("retry", repr(e)[:70])
        time.sleep(15)
    raise SystemExit("no answer from " + u)
def gaia(ids): return pd.concat([pd.read_csv(io.StringIO(post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=f"select source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where source_id in ({','.join(map(str, ids[k:k+2500]))})")))) for k in range(0, len(ids), 2500)])
def wise(d, rad=3, north=0.):
    """nearest AllWISE source at the position of 2010.5"""
    dt = 2010.5 - 2017.5; de = d.dec + d.pmdec * dt / 3.6e6 + north / 3600; ra = d.ra + d.pmra * dt / 3.6e6 / np.cos(np.radians(d.dec)); C = "w4rchi2,w1mpro,w3flux,w3sigflux,w4flux,w4sigflux,cc_flags,ext_flg,j_m_2mass,h_m_2mass,k_m_2mass"
    tb = "|sid                 |ra          |dec         |\n|char                |double      |double      |\n" + "".join(f" {s:<20d} {r:12.7f} {e:12.7f} \n" for s, r, e in zip(d.source_id, ra, de))
    t = post("https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query", data=dict(spatial="Upload", uradius=str(rad), uradunits="arcsec", catalog="allwise_p3as_psd", outfmt="1", selcols=C), files=dict(filename=("t.tbl", tb)))
    L = [l for l in t.splitlines() if not l.startswith("\\")]; h = [c.strip() for c in L[0].strip("|").split("|")]; p = [i for i, c in enumerate(L[0]) if c == "|"]; o = pd.DataFrame([[l[a:b].strip() for a, b in zip(p[:-1], p[1:])] for l in L if l.strip() and l[0] != "|"], columns=h)
    o["source_id"] = o["sid_01" if "sid_01" in o else "sid"].astype(np.int64); o["sep"] = o.dist_x.astype(float)
    for c in C.split(","):
        if c not in ("cc_flags", "ext_flg"): o[c] = pd.to_numeric(o[c], errors="coerce")
    return o.sort_values("sep").drop_duplicates("source_id")[["source_id", "sep"] + C.split(",")]

A["source"] = (A.xw3 >= 5) | (A.xw4 >= 5); A["need"] = 2.5 * np.log10(1 + A.R.clip(0).astype(float)); hi = A.b.abs() > 10; q = A[~A.source & hi]; sg = 1.48 * (q.missing - q.missing.median()).abs().median(); p997 = np.percentile(q.missing, 99.7); A["gap"] = (A.missing - A.need) / sg
print("1. Stars measured again"); strong = A[A.source & (A.R >= .05)]; near = A[(A.teff - 4511).abs().lt(50) & (A.b.abs() > 20) & (A.dist < 250) & ~A.source]; ids = np.unique(np.r_[A.source_id.sample(5000, random_state=int(rng.integers(1e9))), strong.source_id, near.source_id.sample(700, random_state=1)]).astype(np.int64)
G = gaia(ids); W = wise(G); d = G.merge(W, on="source_id").merge(A[["source_id", "teff", "mh", "missing", "b", "R", "xw3", "xw4"]], on="source_id", suffixes=("", "_0")).rename(columns=dict(R="R_0", xw3="xw3_0", xw4="xw4_0")); d = F.energy(F.photosphere(d, M)); d["source"] = (d.xw3 >= 5) & d.okw3 | (d.xw4 >= 5) & d.okw4
s = d[d.source_id.isin(strong.source_id)]; check("strong heat sources repeat", len(s) == len(strong) and np.abs(np.log(s.R / s.R_0)).max() < .05, f"{len(s)} stars with R >= 0.05"); r = d[~d.source_id.isin(strong.source_id)]; w = (r.xw3 - r.xw3_0).abs()[r.okw3 & r.xw3_0.notna()]
check("random stars repeat", (w < .1).mean() > .98, f"{len(w)} stars, same excess to 0.1 sigma in {100 * (w < .1).mean():.1f}%")
print("2. Artificial covers: share found as heat with matching missing light"); base = d[d.okw3 & d.okw4 & ~d.source & (d.b.abs() > 10)]; rec = {}
for T in (100, 150, 300, 600):
    for R in (.03, .1, .3, 1.): x = F.cover(base, R, T); rec[T, R] = (((x.xw3 >= 5) | (x.xw4 >= 5)) & ((x.missing - x.need) / sg > -2) & (x.R >= .9 * R)).mean()
print(pd.Series(rec).unstack().round(2).to_string()); eff = {R: min(v for (T, q), v in rec.items() if q == R) for R in (.03, .1, .3)}; check("recovery", eff[.03] > .42 and eff[.1] > .7 and eff[.3] > .76, "lowest of the four temperatures, with at least 90% of the true heat: " + ", ".join(f"R = {R}: {v:.2f}" for R, v in eff.items()))
print("3. Unrelated infrared sources"); u = wise(G[G.source_id.isin(A.source_id[hi])], 6, 45.); k = (u.w3flux / u.w3sigflux > 5) & (u.w1mpro > 12); n = G.source_id.isin(A.source_id[hi]).sum(); print(f"  {k.sum()} of {n} empty positions have an unrelated W3 source within 6 arcsec ({100 * k.sum() / n:.2f}%)"); check("rate", k.sum() / n < .006)
print("4. Counts"); print(f"  stars {len(A)}, above 10 degrees {hi.sum()}; heat sources {A.source.sum()} and {(A.source & hi).sum()}; missing light: scatter {sg:.3f} mag, 99.7% point {p997:.3f}"); o = []
for R in (.03, .1, .3): k = A.source & hi & (A.R >= .9 * R); c = k & (A.gap > -2); lim = hi.sum() * eff[R] / (chi2.ppf(.95, 2 * c.sum() + 2) / 2); o.append(lim); print(f"  R = {R} (measured at least {.9 * R:.3f}): {k.sum()} heat sources, {c.sum()} of them not too bright for a cover; fewer than 1 star in {lim:.0f} (95%)")
check("limits", abs(o[0] / 11000 - 1) < .12 and abs(o[1] / 38000 - 1) < .08 and abs(o[2] / 67000 - 1) < .08); p = strong[(strong.gap.abs() < 2) & (strong.missing > p997)]; print(p.round(3).to_string(index=False)); check("one star passes", p.source_id.tolist() == [STAR]); print(f"  {len(strong)} stars with R >= 0.05, {(strong.gap < -2).sum()} of them too bright")
print("5. Colour of the missing light"); d["dm"] = 5 * np.log10(100 / d.parallax); x = d[d.source_id == STAR].iloc[0]; m = d[d.source_id.isin(near.source_id)]; bands = {"G": (622, "phot_g_mean_mag"), "J": (1235, "j_m_2mass"), "H": (1662, "h_m_2mass"), "K": (2159, "k_m_2mass"), "W1": (3353, "w1mpro")}; col = []
for n, (l, c) in bands.items(): y = m[c] - m.dm; col.append((n, l, x[c] - x.dm - y.median(), 1.48 * (y - y.median()).abs().median())); print(f"  {n:3s} {l} nm: {col[-1][2]:.2f} +- {col[-1][3]:.2f} mag missing ({len(m)} stars of the same temperature)")
v = m.bp_rp; z = (x.bp_rp - v.median()) / (1.48 * (v - v.median()).abs().median()); check("the missing light is red", col[0][2] - col[4][2] > .5 and z > 3, f"BP-RP is {x.bp_rp - v.median():.2f} mag redder, {z:.1f} sigma")
print("6. Whose dust?"); D = pd.read_csv(HERE + "/dust_on_the_way.csv"); U = "https://zenodo.org/api/records/10658339/files/mean_and_std_healpix.fits/content"; PIX = 43113; dz = []
for i in rng.integers(0, 90, 5):                                                                     # Edenhofer et al. 2023: 786432 pixels per distance shell, first image starts at byte 5760
    for t in range(8):
        r = requests.get(U, headers={"Range": f"bytes={5760 + 4 * (i * 786432 + PIX)}-{5763 + 4 * (i * 786432 + PIX)}"}, timeout=120)
        if r.status_code == 206: break
        time.sleep(20)
    dz.append(abs(np.frombuffer(r.content, ">f4")[0] / D.density[i] - 1))
front, total = [np.interp(q, D.outer_pc, D.A_V) for q in (1000 / x.parallax, 300)]; own = 3.1 / 1.34 * (x.bp_rp - v.median()); check("dust map", max(dz) < 1e-3, f"dust in front of the star A_V = {front:.2f}, whole cloud to 300 pc {total:.2f}; the star needs about {own:.2f}"); check("not the cloud", own > 2 * total)
T = "from gaiadr4.gaia_source g join gaiadr4.ap_rvs a on a.source_id=g.source_id where a.logg_gspspec_calib>4 and a.teff_gspspec_calib between 3850 and 6300 and a.mh_gspspec_calib between -0.8 and 0.5"; get = lambda q: pd.read_csv(io.StringIO(post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY="select g.source_id,g.ra,g.dec,g.parallax,g.bp_rp,a.teff_gspspec_calib as t,a.mh_gspspec_calib as mh " + T + q))))
ref = get(" and g.b>55 and g.parallax>7").dropna(); nei = get(f" and g.parallax>1 and g.parallax_over_error>10 and 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',{x.ra},{x.dec},3))").dropna(); y = lambda d: (d.t.values - 5000) / 500; X = lambda d: np.c_[np.ones(len(d)), y(d), y(d) ** 2, y(d) ** 3, y(d) ** 4, d.mh, d.mh * y(d)]; g = np.ones(len(ref), bool)
for _ in range(8): c = np.linalg.lstsq(X(ref)[g], ref.bp_rp[g], rcond=None)[0]; r = ref.bp_rp - X(ref) @ c; g = r.abs().values < 3 * 1.48 * r.abs().median()
nei["E"] = nei.bp_rp - X(nei) @ c; nei["d"] = 1000 / nei.parallax; me = nei.E[nei.source_id == STAR].iloc[0]; nei = nei[nei.source_id != STAR]; med = []
for a0, b0 in ((40, 90), (90, 110), (110, 130), (130, 160), (160, 220), (220, 300)): q = nei[nei.d.between(a0, b0)]; med.append(q.E.median()); print(f"  {a0}-{b0} pc: {len(q)} stars within 3 degrees, reddening in BP-RP {med[-1]:+.3f}, {(q.E > .25).sum()} stars above 0.25")
check("stars at the same distance are not reddened", abs(med[1]) < .05 and me > .3, f"the star: {me:.2f} mag"); check("22 micrometre source is a point on the star", x.sep < .5 and x.w4rchi2 < 1.5, f"offset {x.sep:.2f} arcsec, chi2 of the point shape {x.w4rchi2:.2f}")
print("7. LAMOST spectra of the star"); from astropy.io import fits
def lamost(o):
    """widths of lithium (670.8 nm) and H-alpha in angstrom, positive = absorption"""
    for t in range(6):
        r = requests.get(f"https://www.lamost.org/dr7/v2.0/spectrum/fits/{o}", timeout=120)
        if r.ok and r.content[:2] == b"\x1f\x8b": break
        time.sleep(15)
    h = fits.open(io.BytesIO(gzip.decompress(r.content))); y, w = h[0].data[0].astype(float), h[0].data[2].astype(float) / (1 + h[0].header["Z"]); out = []
    for c, half, side in ((6709.66, 4, ((-14, -6), (6, 9), (11, 14))), (6564.61, 8, ((-40, -15), (15, 40)))):
        m = np.any([(w > c + a) & (w < c + b) for a, b in side], 0); p = np.polyfit(w[m] - c, y[m], 1); k = abs(w - c) < half; out.append(((1 - y[k] / np.polyval(p, w[k] - c)) * np.gradient(w)[k]).sum())
    return out
s = np.mean([lamost(o) for o in (133604135, 459504135)], 0); C = pd.read_csv(HERE + "/lamost_comparison.csv"); c = np.array([lamost(o) for o in C.ObsID.sample(12, random_state=int(rng.integers(1e9)))]); m = np.median(c, 0); e = 1.48 * np.median(np.abs(c - m), 0)
check("no lithium", s[0] - m[0] < .15, f"width {s[0]:+.2f} A, 12 stars of 4150 to 4250 K {m[0]:+.2f} +- {e[0]:.2f}: excess {s[0] - m[0]:+.2f}"); check("H-alpha in absorption", s[1] > .5, f"width {s[1]:.2f} A, comparison {m[1]:.2f} +- {e[1]:.2f}")
if "--figure" in sys.argv:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False}); f, a = plt.subplots(1, 2, figsize=(13, 5)); y = a[0]; e = A[A.source & (A.R > .003)]; h = e.b.abs() > 10
    y.scatter(e.R[~h], e.missing[~h], s=8, color="#c9ced6", label="within 10 degrees of the Milky Way plane"); y.scatter(e.R[h], e.missing[h], s=11, color="#2f6fb0", label="other stars with heat"); g = np.geomspace(.003, 1.2, 100); t = 2.5 * np.log10(1 + g); y.plot(g, t, color="#c8452f", lw=1.6, label="a cover"); y.fill_between(g, t - 2 * sg, t + 2 * sg, color="#c8452f", alpha=.12, lw=0)
    b = A[A.source_id == STAR].iloc[0]; y.scatter([b.R], [b.missing], s=110, facecolor="none", edgecolor="k", lw=1.5); y.annotate("the one match", (b.R, b.missing), (.075, .5), arrowprops=dict(arrowstyle="-", lw=.8)); y.set_xscale("log"); y.set_ylim(-2.1, .75); y.set_xticks([.003, .01, .03, .1, .3, 1]); y.set_xticklabels(["0.3%", "1%", "3%", "10%", "30%", "100%"]); y.minorticks_off()
    y.set_xlabel("heat, compared with the light still seen"); y.set_ylabel("missing light (magnitudes; negative = too bright)"); y.legend(framealpha=.95, edgecolor="none", fontsize=9.5, loc="lower right"); y.set_title("Heat against missing light", loc="left", fontsize=12)
    y = a[1]; l, v, e = np.array([(c[1] / 1000, c[2], c[3]) for c in col]).T; y.errorbar(l, v, e, fmt="o-", color="#222", capsize=3, label="the star"); y.axhline(b.need, color="#c8452f", lw=1.6, label="a cover with this heat"); y.set_xscale("log"); y.set_xticks(l); y.set_xticklabels([c[0] for c in col]); y.minorticks_off(); y.set_ylim(0, 1.5); y.set_xlabel("band, from red light (G) to 3.4 micrometres (W1)"); y.set_ylabel("missing light (magnitudes)"); y.legend(frameon=False); y.set_title("The missing light of the match is red: dust", loc="left", fontsize=12); f.tight_layout(); f.savefig(HERE + "/figure1.png", dpi=130)
print("ALL CHECKS PASSED" if not BAD else "FAILED: " + ", ".join(BAD)); sys.exit(bool(BAD))
