"""Encounter rate from the DR4 stars themselves (1/Tmax estimator): each star passing the Sun within R (straight line) counts v/(2 d_lim), d_lim = distance at which it reaches the G_RVS limit."""
import numpy as np, pandas as pd
a = pd.read_parquet("data/dynamics/iso/all.parquet"); a = a[a.m_sun.notna()].drop_duplicates("source_id"); rng = np.random.default_rng(0)
g = a.grvs_mag.fillna(a.phot_g_mean_mag - .35 - .35 * a.bp_rp.fillna(1.5)); p = a.parallax + .03; a["v"] = np.sqrt((4.74047 * np.hypot(a.pmra, a.pmdec) / p) ** 2 + a.radial_velocity ** 2) * 1.02271; a["r"] = 1000 / p; a["Mg"] = a.phot_g_mean_mag + 5 * np.log10(p / 100); a["g"] = g
for R in (3, 5):
    for lim in (11.5, 12, 12.5, 13, 13.5):
        s = a[(a.m_sun < R) & (a.g < lim) & (a.rv_expected_sig_to_noise > 5) & (a.parallax / a.parallax_error > 10) & (np.abs(a.radial_velocity) < 300)]; dl = s.r * 10 ** (.2 * (lim - s.g)); ok = dl < 600; w = s.v / (2 * np.sqrt(np.maximum(np.minimum(dl, 600) ** 2 - s.m_sun ** 2, 1e-3))); w = np.where(s.r < 600, w, 0); k = 1 / R ** 2; b = [(rng.poisson(1, len(w)) * w).sum() * k for _ in range(400)]; m = pd.cut(s.Mg, [-10, 4, 8, 10, 12, 14, 20]); print(f"R {R} lim {lim} n {len(s)} rate(<1 pc) {w.sum()*k:.1f} +/- {np.std(b):.1f} per Myr; by M_G", (pd.Series(w * k).groupby(m.values, observed=False).sum()).round(2).to_dict().values())
