"""Round 9b: Gaia DR4 astrometry of the 679 published GD-1 stars with DESI DR2 velocities (Jarvis+ 2026, Zenodo 23599156). Prints errors only, never motions."""
import sys, os, numpy as np, pandas as pd; sys.path.insert(0, "."); from astropy.table import Table; from gdr4 import tap
O = "data/clusters/r10/"; t = Table.read(O + "jarvis/Jarvis_GD1_DESI_DR2_Zenodo/Table7_all.fits").to_pandas(); t = t.apply(lambda c: c.astype(c.dtype.newbyteorder("=")) if c.dtype.kind in "fiu" else c); ids = t.SOURCE_ID.astype("int64").values; out = []
for k in range(0, len(ids), 350):
    out.append(tap.tap("select source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,pmra_pmdec_corr,parallax,parallax_error,phot_g_mean_mag as g,bp_rp,ruwe,ipd_frac_multi_peak,astrometric_excess_noise,visibility_periods_used from gaiadr4.gaia_source where source_id in (%s)" % ",".join(map(str, ids[k:k + 350]))))
d = pd.concat(out).drop_duplicates("source_id"); d.to_parquet(O + "dr4_desi.parquet"); m = t.merge(d, left_on="SOURCE_ID", right_on="source_id", how="left"); m.to_parquet(O + "stars.parquet")
print("published", len(t), "same id in DR4", m.source_id.notna().sum(), "without motion", m[m.source_id.notna()].pmra.isna().sum(), "separation > 0.3 arcsec", (np.hypot((m.ra - m.RA) * np.cos(np.radians(m.dec)), m.dec - m.Dec) * 3600 > .3).sum())
e = np.sqrt(m.pmra_error * m.pmdec_error); e3 = np.sqrt(m.PM_RA_ERR * m.PM_DEC_ERR); kms = 4.74 * 10**(m.DISTMOD / 5 - 2); b = pd.cut(m.g, [10, 15, 16, 17, 17.5, 18, 18.5, 19, 19.5, 21]); print(pd.DataFrame(dict(b=b, dr4=e, dr3=e3, kms4=e * kms, kms3=e3 * kms, thin=m.P_THIN > .5, coc=m.P_COCOON > .5)).groupby("b", observed=True).agg(dict(dr4="median", dr3="median", kms4="median", kms3="median", thin="sum", coc="sum")).round(3))
for n, w in (("thin", m.P_THIN > .5), ("cocoon", m.P_COCOON > .5)):
    s2 = ((e * kms)[w].dropna())**2
    for s in (.5, 1, 2, 4, 6): print(n, "true dispersion", s, "km/s: error of the measured one", round(float((2 * s * s / ((s2 + s * s)**2)).sum()**-.5), 2))
