"""Did the dusty K dwarf fade in 1950? POSS-I plates of 17 June 1950 (blue and red) against later plates, own photometry of
the scanned images, and the DASCH plates of 1949 to 1951 with their limits. Comparison: Gaia stars of the same field."""
import sys, io, os, json, time; sys.path.insert(0, ".")
import numpy as np, pandas as pd, requests
from astropy.io import fits
from astropy.wcs import WCS
from gdr4 import tap
RA, DEC, PMRA, PMDE, S = 236.9690791, -1.4991597, -31.658, -23.519, 4404112795931977984
D = "data/planets/dusty/plates"; os.makedirs(D, exist_ok=True)
g = tap.tap(f"select source_id,ra,dec,pmra,pmdec,phot_g_mean_mag as g,phot_bp_mean_mag as bp,phot_rp_mean_mag as rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{RA},{DEC},0.22)) and phot_g_mean_mag<18.5")
g[["pmra", "pmdec"]] = g[["pmra", "pmdec"]].fillna(0); g["c"] = g.bp - g.rp; me = int(np.where(g.source_id == S)[0][0]); print(len(g), "Gaia stars; target G", g.g[me], "BP-RP", round(g.c[me], 3))
def cut(v):
    fn = f"{D}/{v}.fits"
    if not os.path.exists(fn):
        for t in range(6):
            try:
                r = requests.get("https://archive.stsci.edu/cgi-bin/dss_search", params=dict(v=v, r=RA, d=DEC, e="J2000", h=20, w=20, f="fits", c="none", fov="NONE"), timeout=120)
                if r.content[:6] == b"SIMPLE": open(fn, "wb").write(r.content); break
            except requests.RequestException: pass
            time.sleep(5)
        else: return None
    return fits.open(fn)
for v in ("poss1_blue", "poss1_red", "poss2ukstu_blue", "poss2ukstu_red", "poss2ukstu_ir"):
    h = cut(v)
    if h is None: print(v, "no image"); continue
    H, im = h[0].header, h[0].data.astype(float); date = H.get("DATE-OBS"); yr = float(date[:4]) + (float(date[5:7]) - .5) / 12; w = WCS(H); px = abs(H["CDELT1"] if "CDELT1" in H else 1) * 3600 if "CDELT1" in H else np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    ra = g.ra + (yr - 2017.5) * g.pmra / 3.6e6 / np.cos(np.radians(DEC)); de = g.dec + (yr - 2017.5) * g.pmdec / 3.6e6; x, y = w.all_world2pix(ra, de, 0); ny, nx = im.shape; Y, X = np.mgrid[:ny, :nx]
    sep = np.hypot((g.ra.values[:, None] - g.ra.values) * np.cos(np.radians(DEC)), g.dec.values[:, None] - g.dec.values) * 3600; np.fill_diagonal(sep, 1e9); iso = ~np.any((sep < 20) & (g.g.values[None, :] < g.g.values[:, None] + 3), 1)
    rows = []
    for i in range(len(g)):
        if not (30 < x[i] < nx - 30 and 30 < y[i] < ny - 30): rows.append([np.nan] * 5); continue
        a, b = int(x[i]), int(y[i]); s = slice(b - 25, b + 26), slice(a - 25, a + 26); r0 = np.hypot(X[s] - x[i], Y[s] - y[i]) * px; q = im[s]; k = r0 < 5; bg = np.median(q[(r0 > 15) & (r0 < 25)]); u = np.clip(q - bg, 0, None); sx, sy = (u[k] * X[s][k]).sum() / u[k].sum(), (u[k] * Y[s][k]).sum() / u[k].sum(); r1 = np.hypot(X[s] - sx, Y[s] - sy) * px
        rows.append([(q - bg)[r1 < 8].sum(), (q - bg)[r1 < 6].sum(), np.hypot(sx - x[i], sy - y[i]) * px, q[k].max(), bg])
    f8, f6, off, pk, bg = np.array(rows).T; print(f"\n{v}: {date} {H.get('SURVEY')} {H.get('PLATEID')} emulsion {H.get('EMULSION')} filter {H.get('FILTER')}, target offset {off[me]:.2f} arcsec, peak {pk[me]:.0f} of {im.max():.0f}")
    for nm, fl in (("8 arcsec", f8), ("6 arcsec", f6)):
        for rng_ in (1.0, 1.5):
            m = -2.5 * np.log10(np.where(fl > 0, fl, np.nan)); ref = g.g.values + (.75 * (g.c.values - 1) if "blue" in v else 0)
            ok = iso & np.isfinite(m) & (off < 1.5) & (abs(g.g.values - g.g[me]) < rng_) & g.c.between(.6, 2.3).values; ok[me] = False
            A = lambda k: np.c_[np.ones(len(k)), g.g.values[k] - g.g[me], (g.g.values[k] - g.g[me]) ** 2, g.c.values[k] - g.c[me]]
            idx = np.where(ok)[0]
            for _ in range(4): b, *_ = np.linalg.lstsq(A(idx), m[idx], rcond=None); res = m[idx] - A(idx) @ b; sd = 1.48 * np.median(abs(res - np.median(res))); idx = idx[abs(res) < 4 * sd] if (abs(res) >= 4 * sd).any() else idx
            allr = m[ok] - A(np.where(ok)[0]) @ b; slope = b[1]; d = (m[me] - b[0]); red = ok & (g.c.values > 1.3); rr = m[red] - A(np.where(red)[0]) @ b
            print(f"   {nm}, G within {rng_}: target {d:+.2f} instrumental = {d / slope:+.2f} mag fainter than usual (slope {slope:.2f}); {len(idx)} comparison stars, scatter {sd / slope:.2f}, largest of all {ok.sum()}: {np.nanmax(allr) / slope:+.2f}; {red.sum()} red ones (BP-RP > 1.3): scatter {np.std(rr) / slope if red.sum() else np.nan:.2f}, max {np.nanmax(rr) / slope if red.sum() else np.nan:+.2f}")
print("\nDASCH"); A = "https://api.starglass.cfa.harvard.edu/public/dasch/dr7/"
def js(u, p):
    for t in range(6):
        try:
            r = requests.post(A + u, json=p, timeout=300)
            if r.ok and len(r.text) > 50: return pd.read_csv(io.StringIO("\n".join(r.json())))
        except requests.RequestException: pass
        time.sleep(10)
def star(ra, dec):
    q = js("querycat", dict(refcat="apass", ra_deg=ra, dec_deg=dec, radius_arcsec=8))
    if q is None or not len(q): return None
    q = q.sort_values("num_matches").iloc[-1]; d = js("lightcurve", dict(refcat="apass", gsc_bin_index=int(q.gsc_bin_index), ref_number=int(q.ref_number))); d["std"] = q.stdmag; d["yr"] = 2000 + (d.date_jd - 2451545) / 365.25; return d
k = np.hypot((g.ra - RA), g.dec - DEC); near = g[(abs(g.g - g.g[me]) < .8) & (g.c > .9) & (k < .2) & (k > .003)].sort_values("c", ascending=False).head(12)
L = {"target": star(RA, DEC)}
for r in near.itertuples(): L[str(r.source_id)] = star(r.ra, r.dec); print("  star", r.source_id, round(r.g, 2), round(r.c, 2), None if L[str(r.source_id)] is None else len(L[str(r.source_id)]), flush=True)
pd.concat([d.assign(star=n) for n, d in L.items() if d is not None]).to_parquet(f"{D}/dasch.parquet")
cols = ["yr", "series", "platenum", "magcal_magdep", "limiting_mag_local", "aflags", "bflags"]
d = L["target"]; med = d.magcal_magdep[d.magcal_magdep < 50].median(); print("target median", round(med, 2), "columns", [c for c in d.columns][:60])
q = d[d.yr.between(1949.4, 1951.5) & (d.limiting_mag_local > med + .3)]; print(q[[c for c in cols if c in q]].to_string())
for n, e in L.items():
    if e is None: continue
    m = e.magcal_magdep.where(e.magcal_magdep < 50); md = m.median(); deep = e.limiting_mag_local > md + 1.; bad = deep & (m.isna() | (m > md + .5)); print(f"  {n}: median {md:.2f}, plates at least 1 mag deeper {deep.sum()}, missing or 0.5 fainter {bad.sum()}, years {np.round(e.yr[bad].values, 2).tolist()}")
