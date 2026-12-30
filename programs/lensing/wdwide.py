"""Goal M step b: white dwarfs within 100 pc, G < 19 (local pull of dynamics) and their resolved white dwarf partners: pairs per star and factor 10 of projected separation, by light ratio."""
import glob, numpy as np, pandas as pd; from scipy.spatial import cKDTree
O = "data/lensing/wd/"; import os; os.makedirs(O, exist_ok=True); u = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
f = O + "near.parquet"
if not os.path.exists(f):
    L = []
    for p in sorted(glob.glob("data/dynamics/hw/s5/*.parquet")):
        x = pd.read_parquet(p); x["MG"] = x.phot_g_mean_mag + 5 * np.log10(x.parallax.clip(lower=.1) / 100); L.append(x[(x.parallax > 8) & (x.phot_g_mean_mag < 20.9) & (x.MG > np.where(x.bp_rp.notna(), 8.6 + 3.2 * x.bp_rp.fillna(0), 9.5))])
    d = pd.concat(L).drop_duplicates("source_id").reset_index(drop=True); d.to_parquet(f)
s = pd.read_parquet(f); print(len(s), s.columns.tolist()); e0 = s.groupby((s.phot_g_mean_mag * 2).round() / 2).parallax_error.quantile([.05, .16, .5]).unstack(); print(e0.round(3).T.to_string())
# --- clean stars and pairs
GG = [13, 14, 15, 16, 17, 17.5, 18, 18.5, 19, 19.5, 20, 20.5, 21]; EE = [.011, .014, .020, .031, .050, .065, .089, .119, .163, .228, .341, .5, .8]; ex = lambda g: np.interp(g, GG, EE)
s["x"] = s.parallax_error / ex(s.phot_g_mean_mag); G = s.phot_g_mean_mag
S = s[(s.parallax > 10) & (G < 19) & (s.x < 2.2) & s.bp_rp.notna()].reset_index(drop=True); C = s[(G < 20.7) & (s.x < 4) & (s.parallax / s.parallax_error > 8)].reset_index(drop=True)
import astropy.units as U; from astropy.coordinates import SkyCoord; b = np.abs(SkyCoord(S.ra.values * U.deg, S.dec.values * U.deg).galactic.b.deg); print("stars", len(S), "share at |b| > 30: %.3f (0.5 if isotropic)" % (b > 30).mean(), "by G", np.histogram(S.phot_g_mean_mag, [0, 16, 17, 18, 18.5, 19])[0])
def pairs(off=0.):
    t = cKDTree(u(C.ra, C.dec)); I = t.query_ball_point(u(S.ra, S.dec + off), np.radians(3 * S.parallax.values / 3600)); i = np.repeat(np.arange(len(S)), [len(q) for q in I]); j = np.concatenate([np.array(q, int) for q in I]); a, c = S.iloc[i].reset_index(drop=True), C.iloc[j].reset_index(drop=True)
    th = 2 * np.degrees(np.arcsin(np.linalg.norm(u(a.ra, a.dec + off) - u(c.ra, c.dec), axis=1) / 2)) * 3600; sep = th / a.parallax * 1000; dv = np.hypot(a.pmra - c.pmra, a.pmdec - c.pmdec) * 4.74 / a.parallax; edv = np.hypot(c.pmra_error, a.pmra_error) * 4.74 / a.parallax
    k = (a.source_id != c.source_id) & (c.phot_g_mean_mag >= a.phot_g_mean_mag) & (np.abs(a.parallax - c.parallax) < 4 * np.hypot(a.parallax_error, c.parallax_error) + .03 * a.parallax) & (dv < 1.3 * 42 * np.sqrt(1.6 / sep) + 3 * edv + .3)
    return pd.DataFrame(dict(id1=a.source_id, id2=c.source_id, sep=sep, th=th, plx=a.parallax, G1=a.phot_g_mean_mag, dG=c.phot_g_mean_mag - a.phot_g_mean_mag, col=c.bp_rp, MG2=c.MG, dv=dv))[k]
P = pairs(); Q = pd.concat([pairs(.5), pairs(-.5)]); P.to_csv(O + "wide.csv", index=False); S.to_parquet(O + "stars.parquet"); print("pairs", len(P), "chance", len(Q) / 2, "no colour", P.col.isna().sum())
from scipy.stats import gamma
def rate(P, S, lo, hi, tmin, gm=19, dm=9, col=None):
    st = S[S.phot_g_mean_mag < gm]; n = (1000 / st.parallax * tmin < lo).sum(); q = lambda p: p[(p.G1 < gm) & (p.dG < dm) & p.sep.between(lo, hi) & (1000 / p.plx * tmin < lo) & (p.col.notna() if col else True)]; x, y = len(q(P)), len(q(Q)) / 2; L = np.log10(hi / lo); g = gamma.ppf([.16, .5, .84], x + .5) / n / L * 100; return f"{lo:5d}-{hi:<5d} th>{tmin} G<{gm} dG<{dm} {'colour' if col else 'all   '} stars {n:6d} pairs {x:4d} chance {y:5.1f}  {g[1]:.2f} ({g[0]:.2f} to {g[2]:.2f})%"
for gm in (17.5, 19):
    for dm in (9, 1.5):
        for lo, hi, t in ((20, 40, .4), (40, 80, .4), (40, 80, .6), (60, 120, .6), (120, 240, .6), (120, 240, 1.2), (240, 1500, 1.2), (240, 1500, 2)): print(rate(P, S, lo, hi, t, gm, dm))
        print(rate(P, S, 240, 1500, 2, gm, dm, True))
