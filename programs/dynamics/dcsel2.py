"""Goal D: parents that DR4 solved as binaries with a long period and a large photocentre orbit, or left unsolved at high ruwe. Output data/dynamics/vol/sel200b.parquet"""
import sys, glob, os, numpy as np, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap, tap_async
D = "data/dynamics/vol/"; C = tap("select column_name, table_name from tap_schema.columns where table_name in ('gaiadr4.nss_two_body_orbit', 'gaiadr4.nss_multiple_orbits')"); print({t: g.column_name.tolist()[:45] for t, g in C.groupby("table_name")} if "-v" in sys.argv else len(C))
o = []
for t in ("nss_two_body_orbit", "nss_multiple_orbits"):
    q = tap_async(f"select source_id, solution_type, period, eccentricity, parallax, a_thiele_innes, b_thiele_innes, f_thiele_innes, g_thiele_innes, significance from gaiadr4.{t} where parallax > 4.5 and period > 1300", poll=4, verbose=False); q["tab"] = t; o.append(q); print(t, len(q))
o = pd.concat(o); a, b, f, g = (o[c + "_thiele_innes"] for c in "abfg"); u, w = (a**2 + b**2 + f**2 + g**2) / 2, a * g - b * f; o["a0"] = np.sqrt(u + np.sqrt(np.maximum(u**2 - w**2, 0))); o["yr"] = o.period / 365.25; o.to_parquet(D + "nsslong.parquet")
p = pd.concat([pd.read_parquet(x) for x in glob.glob(D + "p200/*.parquet")]); p["MG"] = p.phot_g_mean_mag + 5 * np.log10(p.parallax / 100); p = p[p.MG.between(3, 8.2)]; k = o.merge(p[["source_id", "parallax", "phot_g_mean_mag", "bp_rp", "MG"]], on="source_id", suffixes=("_nss", "")); k["Ad"] = k.a0 / k.parallax_nss / k.yr**(2 / 3)
c = pd.read_csv("nodes/dark-companions-100pc/orbits.csv"); c = c[c.dark & (c.P > 5) & (c.M2_if_dark > .45)].merge(o, on="source_id", how="left", suffixes=("", "_n")); c["Ad"] = c.a0 / c.parallax_n / c.yr**(2 / 3); print("100 pc dark P > 5, M > 0.45:", len(c), "with DR4 orbit", c.period.notna().sum(), "DR4 period/mine", (c.yr / c.P).quantile([.05, .5, .95]).round(2).tolist(), "smallest DR4 A", c.Ad.min().round(3), "5%", c.Ad.quantile(.05).round(3), "solution", c.solution_type.value_counts().to_dict())
print("parents with a long DR4 orbit", k.source_id.nunique(), {x: int(k[(k.Ad > x) & (k.yr > 4)].source_id.nunique()) for x in (.15, .2, .25, .3, .35)}); k.to_parquet(D + "sel200b_nss.parquet")
