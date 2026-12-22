"""Wide-binary candidates from data/dynamics/wb/stars_*.parquet. No velocity statistic is printed or saved in the clear for low accelerations.
Steps: neighbour search to 30 kAU, parallax agreement, loose bound cut (v < 5 v_circ), isolation, shifted-sky chance pairs.
Output: data/dynamics/wb_pairs.parquet (real) and wb_chance.parquet (8 position shifts)."""
import glob, os, sys, time, numpy as np, pandas as pd
from scipy.spatial import cKDTree
KV, GAU = 4.740470463, 29.7846918          # km/s per AU/yr; sqrt(G Msun/AU) in km/s
A = np.array  # DR4 mass-luminosity anchors (2612.03650 Table 2, median relation) completed in between by mlr.py
def load():
    f = sorted(glob.glob("data/dynamics/wb/stars_96_*.parquet") + glob.glob("data/dynamics/wb/stars_384_*.parquet") + glob.glob("data/dynamics/wb/stars_1536_*.parquet")); s = pd.concat([d for d in (pd.read_parquet(x) for x in f) if len(d)], ignore_index=True); return f, s.drop_duplicates("source_id").reset_index(drop=True)
def unit(ra, dec): a, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
def pairs(s, shift=0.0, smax=30000.0):
    """Index pairs with projected separation below smax and parallaxes agreeing within 3 sigma. shift [deg]: offset of the second copy in Galactic longitude."""
    u = unit(s.l.values, s.b.values); v = unit(s.l.values + shift, s.b.values) if shift else u; plx = s.parallax.values; o = []
    # shells in parallax so that the angular search radius fits the distance
    ed = np.r_[4, 5, 6.5, 9, 13, 20, 40, 1000]
    for lo, hi in zip(ed[:-1], ed[1:]):
        i = np.where((plx >= lo) & (plx < hi))[0]; j = np.where((plx >= lo * .93) & (plx < hi * 1.08))[0]; r = np.radians(smax * hi / 1000 / 3600) if hi < 900 else np.radians(smax * 300 / 1000 / 3600)
        c = cKDTree(v[i]).sparse_distance_matrix(cKDTree(u[j]), r, output_type="coo_matrix") if len(i) and len(j) else None
        if c is not None: o.append(np.c_[i[c.row], j[c.col], c.data])
    o = np.vstack(o); a, b, th = o[:, 0].astype(int), o[:, 1].astype(int), o[:, 2]; k = a != b; a, b, th = a[k], b[k], th[k]
    e = np.hypot(s.parallax_error.values[a], s.parallax_error.values[b]); pm = (plx[a] / s.parallax_error.values[a] ** 2 + plx[b] / s.parallax_error.values[b] ** 2) / (1 / s.parallax_error.values[a] ** 2 + 1 / s.parallax_error.values[b] ** 2)
    sep = np.degrees(th) * 3600 / pm * 1000; dp = np.abs(plx[a] - plx[b]); k = (sep < smax) & (sep > 100) & (dp < 3 * np.hypot(e, .03) + pm ** 2 * 3 * sep / 206265e3)
    a, b, sep, pm = a[k], b[k], sep[k], pm[k]
    if not shift: k = s.phot_g_mean_mag.values[a] <= s.phot_g_mean_mag.values[b]; k &= ~((s.phot_g_mean_mag.values[a] == s.phot_g_mean_mag.values[b]) & (a > b)); a, b, sep, pm = a[k], b[k], sep[k], pm[k]
    return a, b, sep, pm
if __name__ == "__main__":
    t = time.time(); f, s = load(); print(len(f), "files", len(s), "stars %.0fs" % (time.time() - t), flush=True)
    a, b, sep, pm = pairs(s); print("real", len(a), "%.0fs" % (time.time() - t), flush=True)
    for h in np.histogram(sep, [100, 200, 500, 1000, 2000, 5000, 10000, 20000, 30000]): print(h)
