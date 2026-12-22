"""(a) Who are the matched controls that look as accelerated as HD 7977? (b) Proper-motion anomaly 1991-2017.5 (Tycho-2 position) versus 2017.5 for HD 7977 and controls."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
from gdr4.tap import tap_async
from scipy.spatial import cKDTree
S = 510911618569239040; r = pd.read_parquet("data/dynamics/false_acc.parquet"); h = r[r.source_id == S].iloc[0]; c = r[(r.source_id != S) & (r.n > 30)]
big = c[(c.dlnL >= h.dlnL) & (c.acc >= h.acc)]; print("as extreme: %d of %d; DPAC NSS solution %d; RUWE>1.4 or missing %d" % (len(big), len(c), big.astrometry_origin.str.startswith("nss").sum(), (~(big.ruwe < 1.4)).sum()))
k = c[(c.dlnL < 10)]; print("quiet controls %d: formal acceleration pull, median sig %.2f (1.18 expected) -> error inflation %.2f" % (len(k), k.sig.median(), k.sig.median() / 1.1774), "| HD 7977 significance after inflation %.1f" % (h.sig / (k.sig.median() / 1.1774)))
G = tap_async("select source_id, ra, dec, ra*1000000 as r6, dec*1000000 as d6 from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',20.1317,61.8825,9)) and phot_g_mean_mag between 8.4 and 9.4 and bp_rp between 0.45 and 1.1", poll=2)
T = tap_async("select id, ra, dec, ra*1000000 as r6, dec*1000000 as d6, ep_ra1990, ep_de1990, e_ra_deg, e_de_deg from public.tycho2 where 1=contains(point('ICRS',ra,dec),circle('ICRS',20.13,61.88,9.1)) and vt_mag between 8.2 and 10.2 and ep_ra1990 is not null", poll=2)
u = lambda d: np.c_[np.cos(np.radians(d.dec)) * np.cos(np.radians(d.ra)), np.cos(np.radians(d.dec)) * np.sin(np.radians(d.ra)), np.sin(np.radians(d.dec))]
dd, i = cKDTree(u(T)).query(u(G)); G = G.assign(sep=dd * 206265).join(T.iloc[i].reset_index(drop=True), rsuffix="_t"); G = G[G.sep < 3]
from gdr4 import fit
import cdnraw as C
rows = []
for x in G.itertuples():
    if not os.path.exists(f"{C.RAW}/{x.source_id}.parquet"): continue
    try: z = fit.linear(C.load(x.source_id), 2)
    except Exception: continue
    ta, td = x.ep_ra1990 - 27.5, x.ep_de1990 - 27.5; cd = np.cos(np.radians(x.dec))
    # position offsets of the 7p fit from the DR4 reference position are below 2 mas and negligible against Tycho's 8 mas
    ma, md = (x.r6_t - x.r6) * 3.6 * cd / ta, (x.d6_t - x.d6) * 3.6 / td; ea, ed = x.e_ra_deg / -ta, x.e_de_deg / -td
    rows.append((x.source_id, ma, ea, md, ed, z["p"]["pmra"], z["p"]["pmdec"], ma - z["p"]["pmra"], md - z["p"]["pmdec"]))
p = pd.DataFrame(rows, columns="source_id ma ea md ed pa pd da dd".split()); p["chi"] = np.hypot(p.da / p.ea, p.dd / p.ed); p = p.merge(r[["source_id", "dlnL", "acc"]], on="source_id"); p.to_parquet("data/dynamics/pma7977.parquet")
x = p[p.source_id == S].iloc[0]; print("HD 7977 mean 1991-2017.5 pm %.2f+-%.2f %.2f+-%.2f, 2017.5 pm %.2f %.2f, anomaly %.2f %.2f mas/yr, chi %.2f" % (x.ma, x.ea, x.md, x.ed, x.pa, x["pd"], x.da, x.dd, x.chi))
q = p[p.source_id != S]; s = q[q.dlnL < 10]; print("controls quiet %d: median chi %.2f, fraction above HD 7977 %.4f | accelerating (dlnL>30) %d: fraction above %.3f" % (len(s), s.chi.median(), (s.chi >= x.chi).mean(), (q.dlnL > 30).sum(), (q[q.dlnL > 30].chi >= x.chi).mean()))
b = q[(q.dlnL >= h.dlnL * .5) & (q.chi >= x.chi)]; print("controls with both signs:", len(b))
print(tap_async("select top 1 * from public.hipparcos", poll=2, verbose=False).columns.tolist())
