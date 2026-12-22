"""Goal D, repaired preselection: every DR4 orbit type (Thiele-Innes or semi_major_axis), binary parallax, stars without a gaia_source parallax included.
Outputs vol/nssall.parquet (one row per source: largest A of its solutions, P > 1300 d, parallax > 2.7 mas, with photometry) and vol/sel200c.parquet (100 to 200 pc, P > 4 yr, A > 0.30, FGK, G < 16, not fitted yet)"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["."]
from gdr4.tap import tap_async
D = "data/dynamics/vol/"
c = pd.read_parquet(D + "nsscamp.parquet"); c["a0"] = c.semi_major_axis; q = pd.read_parquet(D + "nsslong.parquet"); h = pd.read_parquet("data/dynamics/hw/nss.parquet").drop(columns=["parallax"]).rename(columns=dict(plx_nss="parallax")); K = ["source_id", "solution_type", "period", "eccentricity", "parallax", "a0", "significance"]
a = pd.concat([x[x.a0.notna()][K] for x in (c, q, h)]).drop_duplicates(["source_id", "solution_type"]); a["yr"] = a.period / 365.25; a["Ad"] = a.a0 / a.parallax / a.yr**(2 / 3); a = a[a.parallax > 0]; mx = a.groupby("source_id").Ad.transform("max"); a["ntype"] = a.groupby("source_id").source_id.transform("size"); a = a[a.Ad == mx].drop_duplicates("source_id"); print("sources", len(a))
Q = lambda t, lo, hi: tap_async(f"select g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax as plx_gs, g.phot_g_mean_mag, g.bp_rp, g.ruwe from gaiadr4.{t} as o join gaiadr4.gaia_source as g on o.source_id = g.source_id where o.parallax >= {lo} and o.parallax < {hi} and o.period > 1300", poll=4, verbose=False, maxwait=1500)
def get(*z):
    for k in range(4):
        try: r = Q(*z); print(z, len(r), flush=True); return r
        except Exception as e: print(z, repr(e)[-60:], flush=True)
    raise SystemExit("archive")
h0 = pd.read_parquet("data/dynamics/hw/nss.parquet").rename(columns=dict(parallax="plx_gs"))
g = pd.concat([h0] + [get("nss_two_body_orbit", *z) for z in ((5.15, 6), (6, 7), (7, 9), (9, 14), (14, 1000))] + [get("nss_multiple_orbits", 5.15, 1000)])[["source_id", "ra", "dec", "pmra", "pmdec", "plx_gs", "phot_g_mean_mag", "bp_rp", "ruwe"]].drop_duplicates("source_id"); a = a.merge(g, on="source_id", how="left"); print("no photometry", a.phot_g_mean_mag.isna().sum(), "gaia_source parallax null", a.plx_gs.isna().mean())
a["G"] = a.phot_g_mean_mag; a["MG"] = a.G + 5 * np.log10(a.parallax / 100); a.to_parquet(D + "nssall.parquet"); s = a[a.parallax.between(5, 10) & (a.yr > 4) & (a.Ad > .3) & a.MG.between(3, 8.2) & (a.G < 16)]; o = pd.read_parquet(D + "sel200b.parquet"); s = s.assign(old=s.source_id.isin(o.source_id)); print("100 to 200 pc FGK, A > 0.3:", len(s), "new", (~s.old).sum(), "| by A", pd.crosstab(pd.cut(s.Ad, [.3, .4, .5, .6, .7, .8, 1, 5]), s.old).to_string()); s[~s.old].to_parquet(D + "sel200c.parquet")
F = set().union(*[set(pd.read_parquet(f, columns=["source_id"]).source_id) for f in (D + "fgkfit.parquet", "data/dynamics/bhw/gap_fit.parquet", "data/dynamics/bhw/ext_fit.parquet")]); z = a[(a.parallax > 10) & (a.yr > 4) & a.MG.between(3, 8.2) & (a.Ad > .3)]; print("WITHIN 100 pc: DR4 orbits with A > 0.3", len(z), "never fitted by me", (~z.source_id.isin(F)).sum()); print(z[~z.source_id.isin(F)].sort_values("Ad")[["source_id", "solution_type", "yr", "eccentricity", "parallax", "plx_gs", "G", "bp_rp", "Ad", "significance", "ruwe"]].tail(40).to_string()); z[~z.source_id.isin(F)].to_parquet(D + "miss100.parquet")
