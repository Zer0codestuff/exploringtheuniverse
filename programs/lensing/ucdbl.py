"""Real doubles NOT chosen by Gaia: ultracool binaries with measured orbits (Dupuy and Liu 2017, separations from Keck and Hubble).  ucdbl.py list"""
import sys, os; sys.path[:0] = ["."]; import io, time, requests, numpy as np, pandas as pd; from astropy_healpix import HEALPix; import astropy.units as u; O = "data/lensing/realdbl/"
def rd(t): L = [l.rstrip("\n") for l in open(f"{O}dl17_table{t}.tsv", errors="replace") if l.strip() and not l.startswith("#")]; return pd.DataFrame([l.split("\t") for l in L[3:]], columns=L[0].split("\t")).apply(lambda c: c.str.strip())
def adql(q):
    for k in range(25):
        try:
            r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=60)
            if r.status_code == 200 and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text))
        except requests.RequestException: pass
        time.sleep(4)
    raise RuntimeError("archive")
p = rd(4); p["MJD"] = p.MJD.astype(float); p = p.sort_values("MJD").groupby("ID").agg(ra=("RAJ2000", "last"), dec=("DEJ2000", "last"), mjd=("MJD", "last"), ra0=("RAJ2000", "first"), dec0=("DEJ2000", "first"), mjd0=("MJD", "first")).astype(float).reset_index(); s = rd(2); s["MJD"] = pd.to_numeric(s.MJD, errors="coerce"); s["Sep"] = s.Sep.astype(float)
H = HEALPix(4096, order="nested"); w = 2 ** 35; f = (57754 - p.mjd) / (p.mjd - p.mjd0); p["r"], p["d"] = p.ra + f * (p.ra - p.ra0), p.dec + f * (p.dec - p.dec0); L = []
for a in p.itertuples():
    c = sorted({int(H.lonlat_to_healpix((a.r + i * 2 / 3600 / np.cos(np.radians(a.d))) * u.deg, (a.d + j * 2 / 3600) * u.deg)) for i in (-1, 0, 1) for j in (-1, 0, 1)}); d = adql("select source_id, ra, dec, raw_g_mean_mag as g, ipd_gof_harmonic_amplitude as amp, ipd_frac_multi_peak as fmp, pmra, pmdec from gaiadr4.all_source_astrometry where " + " or ".join(f"source_id between {x * w} and {x * w + w - 1}" for x in c)); d["off"] = np.hypot((d.ra - a.r) * np.cos(np.radians(a.d)), d.dec - a.d) * 3600; d = d[d.off < 2.5]; e = s[s.ID == a.ID].dropna(subset=["MJD"]); e = e.iloc[(e.MJD - 57300).abs().argsort()[:1]]
    for x in d.itertuples(): L.append((a.ID, x.source_id, x.g, x.amp, x.fmp, x.off, e.Sep.iloc[0] if len(e) else np.nan, e.MJD.iloc[0] if len(e) else np.nan))
L = pd.DataFrame(L, columns="name source_id g amp fmp off lsep lmjd".split()); L.to_csv(O + "uc.csv", index=False); print(len(p), len(L)); print(L.round(2).to_string())
