"""Background stars near the paths of nearby neutron stars (positions, epochs and motions typed in from the ATNF catalogue and the discovery papers, good to about 0.3 arcsec) -> data/lensing/weigh/ns.csv"""
import sys; sys.path[:0] = [".", "programs/lensing"]
import numpy as np, pandas as pd, weigh_pairs as P
from concurrent.futures import ThreadPoolExecutor
N = """J1856-3754 18:56:35.67 -37:54:35.5 2002.0 326.6 -61.9 8.16
J0720-3125 07:20:24.96 -31:25:50.1 2002.0 -93.9 52.8 2.8
Geminga 06:33:54.31 17:46:14.9 2009.5 142.2 107.4 4.0
B1929+10 19:32:13.95 10:59:32.4 2000.0 94.1 43.0 2.77
J0108-1431 01:08:08.35 -14:31:50.2 2009.0 75.1 -152.5 4.2
B1133+16 11:36:03.12 15:51:14.2 2000.0 -73.8 366.6 2.69
J2144-3933 21:44:12.06 -39:33:56.9 2000.0 -57.9 -155.9 6.05
B0656+14 06:59:48.13 14:14:21.5 2000.0 44.1 -2.4 3.47
B0950+08 09:53:09.31 07:55:35.8 2000.0 -2.1 29.5 3.82
B0833-45 08:35:20.61 -45:10:34.9 2000.0 -49.7 29.9 3.5
J1932+1059 19:32:13.95 10:59:32.4 2000.0 94.1 43.0 2.77
B0823+26 08:26:51.38 26:37:21.3 2000.0 61.0 -90.3 2.0""".splitlines()
h = lambda s: (lambda a: (abs(float(a[0])) + float(a[1]) / 60 + float(a[2]) / 3600) * (-1 if s[0] == "-" else 1))(s.split(":"))
def one(l):
    n, a, d, ep, pa, pd_, px = l.split(); pa, pd_, px = float(pa), float(pd_), float(px); D = h(d) + pd_ * (2017.5 - float(ep)) / 3.6e6; A = h(a) * 15 + pa * (2017.5 - float(ep)) / 3.6e6 / np.cos(np.radians(D)); x = P.job(f"SELECT source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag AS gm FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({A:.7f},{D:.7f},{10 / 3600:.6f}))")
    if x is None or not len(x): return None
    t = np.linspace(-2.9, 2.55, 60); E = ((A - x.ra.values) * np.cos(np.radians(D)) * 3600)[:, None] + (pa - x.pmra.fillna(0).values)[:, None] * t / 1e3; Nn = ((D - x.dec.values) * 3600)[:, None] + (pd_ - x.pmdec.fillna(0).values)[:, None] * t / 1e3; r = np.hypot(E, Nn).min(1); return x.assign(ns=n, dmin=r, shift_mas=8.144 * 1.4 * px / r / 1e3)
with ThreadPoolExecutor(1) as ex: R = [r for r in ex.map(one, N) if r is not None]
R = pd.concat(R).sort_values("shift_mas", ascending=False); R.to_csv(P.O + "/ns.csv", index=False); print(R[["ns", "source_id", "gm", "dmin", "shift_mas"]].head(12).round(4).to_string(index=False))
