"""Gaia DR4 stars around a globular cluster: download, polar proper motion components, colour-magnitude and quality selection."""
import sys, numpy as np, pandas as pd
import os; HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = pd.read_csv(HERE + "/clusters.csv").set_index("name"); KM = 4.74047
def load(n, gmax=18.0, gmin=11., clean=True, pre=""):
    q = T.loc[n]; d = get(n); d = d[d.phot_g_mean_mag.between(gmin, gmax) & d.bp_rp.notna() & d.pmra.notna()].copy(); a0, d0 = np.radians(q.ra), np.radians(q.dec); a, b = np.radians(d.ra.values), np.radians(d.dec.values)
    tr = lambda a, b: (np.stack([-np.sin(a), np.cos(a), 0 * a], -1), np.stack([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)], -1), np.stack([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)], -1))
    e, no, r = tr(a0, d0); E, N, R = tr(a, b); V = KM * q.D * (q.pmra * e + q.pmdec * no) + q.rv * r; ex, ey = E @ V / KM / q.D, N @ V / KM / q.D
    x, y = R @ e, R @ no; z = R @ r; d["r"] = np.arctan2(np.hypot(x, y), z) * q.D * 1e3; ph = np.arctan2(x, y); d["ph"] = ph                       # pc; position angle
    u, v = (d.pmra - ex) * KM * q.D, (d.pmdec - ey) * KM * q.D; s, c = np.sin(ph), np.cos(ph); d["vr"], d["vt"] = u * s + v * c, u * c - v * s
    d["er"] = KM * q.D * np.sqrt((s * d.pmra_error) ** 2 + (c * d.pmdec_error) ** 2 + 2 * s * c * d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error); d["et"] = KM * q.D * np.sqrt((c * d.pmra_error) ** 2 + (s * d.pmdec_error) ** 2 - 2 * s * c * d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error)
    zp = (d.parallax - (1 / q.D - .03)) / np.hypot(d.parallax_error * 1.2, .02); d = d[zp.abs() < 3.5]
    if clean: d = d[~(d.ruwe > 1.3) & (d.ipd_frac_multi_peak <= 5) & ~(d.ipd_gof_harmonic_amplitude > .15) & (d.visibility_periods_used > 12)]
    # colour-magnitude filter from the inner stars
    i = d[(d.r < 2.5 * q.rhm) & (d.r > .3 * q.rhm) & (np.hypot(d.vr, d.vt) < 3.5 * np.hypot(q.sig0, d.er))]; gb = np.arange(gmin, gmax + .25, .25); md, wd = [], []
    for g in gb: z = i[(i.phot_g_mean_mag - g).abs() < .3].bp_rp; md.append(z.median() if len(z) > 8 else np.nan); wd.append(np.clip(1.4826 * (z - z.median()).abs().median(), .02, .12) if len(z) > 8 else np.nan)
    md, wd = pd.Series(md).interpolate(limit_direction="both").values, pd.Series(wd).interpolate(limit_direction="both").values; d = d[(d.bp_rp - np.interp(d.phot_g_mean_mag, gb, md)).abs() < 3 * np.interp(d.phot_g_mean_mag, gb, wd)]; return d, q


COL = "source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,ipd_gof_harmonic_amplitude,visibility_periods_used"
def get(n, gmax=18):
    """cone of 1.35 Jacobi radii, G < 18, proper motion window, by range reads from the public bulk files (the archive server is not needed)"""
    import re, time, requests, healpy as hp, fsspec, pyarrow.parquet as pq; from concurrent.futures import ThreadPoolExecutor
    f = f"{HERE}/cache/{n}.csv"; os.makedirs(HERE + "/cache", exist_ok=True); C = COL.split(",")
    if os.path.exists(f): return pd.read_csv(f)
    q = T.loc[n]; rad = min(1.35 * q.ang, 2.6); w = max(3.5 * q.sig0 / 4.74 / q.D, 1.2); U = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/"; fs = fsspec.filesystem("http", block_size=2 ** 20); X = []
    P = np.sort(hp.query_disc(4096, hp.ang2vec(q.ra, q.dec, lonlat=True), np.radians(rad), inclusive=True, nest=True)).astype(np.int64)
    for x in re.findall(r"data/\S+?\.parquet", requests.get(U + "_data_file_sizes.txt", timeout=60).text):
        g = re.search(r"region=([0-9a-fA-F]+)", x)[1]; lv = len(g) - 1; pix = int(g[0], 16) * 4 ** lv + (int(g[1:], 4) if lv else 0); lo, hi = pix << (59 - 2 * lv), ((pix + 1) << (59 - 2 * lv)) - 1
        if np.searchsorted(P << 35, hi, "right") > np.searchsorted(((P + 1) << 35) - 1, lo, "left"): X.append(x)
    def rows(x):
        for a in range(7):
            try:
                with fs.open(U + x, cache_type="readahead") as h:
                    p = pq.ParquetFile(h); j = p.schema_arrow.names.index("source_id"); O = []
                    for r in range(p.metadata.num_row_groups):
                        s = p.metadata.row_group(r).column(j).statistics
                        if np.searchsorted(P, s.max >> 35, "right") > np.searchsorted(P, s.min >> 35, "left"): d = p.read_row_group(r, C).to_pandas(); d = d[np.isin(d.source_id.values >> 35, P)]; O.append(d[(d.phot_g_mean_mag < gmax) & ((d.pmra - q.pmra).abs() < w) & ((d.pmdec - q.pmdec).abs() < w) & (d.parallax < 1 / q.D + .35)])
                    return pd.concat(O) if O else None
            except Exception as e: time.sleep(3 * 2 ** a); err = e
        raise IOError(x + str(err))
    with ThreadPoolExecutor(6) as ex: d = pd.concat([y for y in ex.map(rows, X) if y is not None]).drop_duplicates("source_id")
    d.to_csv(f, index=False); return d
