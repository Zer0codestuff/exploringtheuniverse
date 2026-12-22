"""Which periods do the two velocity statistics see? Simulated companions on the normal control giants, with their own errors, number and span of visits; and the SDSS visit scatter of giants in living clusters. No N-rich star is read."""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import dr19rv2 as V; from scipy.stats import gamma
r = np.random.default_rng(1); S = pd.read_parquet("data/clusters/dr19/nodestars_rv.parquet").merge(pd.read_parquet(V.C), on="source_id"); S["base"] = S.max_mjd - S.min_mjd; c = S[(S.n_rich == 0) & (S.ce_fe <= .3)]
def rv(t, P, e, m2, M1=.8):                                                 # t (n, k) in days
    n = len(P); ci = r.uniform(size=n); K = 212.9 * m2 * np.sqrt(1 - ci ** 2) / (M1 + m2) ** (2 / 3) / P ** (1 / 3) / np.sqrt(1 - e ** 2); M = 2 * np.pi * (t / P[:, None] + r.uniform(size=n)[:, None]); E = M.copy()
    for _ in range(60): E = M + e[:, None] * np.sin(E)
    f = 2 * np.arctan2(np.sqrt(1 + e)[:, None] * np.sin(E / 2), np.sqrt(1 - e)[:, None] * np.cos(E / 2)); w = r.uniform(0, 6.2832, n)[:, None]; return K[:, None] * (np.cos(f + w) + (e * np.cos(w[:, 0]))[:, None])
Pb = np.array([10, 30, 100, 300, 1000, 3000, 10000]); lab = ["10-30 d", "30-100 d", "100-300 d", "300-1000 d", "3-8 yr", "8-27 yr"]
def draw(q, M=40000): q = q.sample(M, replace=True, random_state=2); P = 10 ** r.uniform(1, 4, M); e = np.where(P < 100, r.uniform(0, .1, M), r.uniform(0, .6, M)); m2 = r.uniform(.15, .7, M); a = 215 * ((.8 + m2) * (P / 365.25) ** 2) ** (1 / 3); return q, P, e, m2, q.R.values < .4 * a * (1 - e)
g = c[c.rv_renormalised_gof.notna() & (c.rv_nb_transits > 4) & (c.MG > -1.5)]; q, P, e, m2, ok = draw(g); n = q.rv_nb_transits.values.astype(int); s = q.radial_velocity_error.values * np.sqrt(n) / 1.2533; K = n.max(); t = np.sort(r.uniform(0, 2000, (len(q), K)), 1); m = np.arange(K)[None] < n[:, None]; y = np.where(m, rv(t, P, e, m2) + r.normal(size=t.shape) * s[:, None], np.nan); nu = n - 1; ru = np.nanvar(y, axis=1, ddof=1) / s ** 2; F2 = np.sqrt(4.5 * nu) * (ru ** (1 / 3) + 2 / (9 * nu) - 1)
print("RVS: controls with M_G > -1.5: error per transit %.2f km/s (median), %d transits" % (np.median(s), np.median(n))); T = pd.cut(P[ok], Pb, labels=lab)
for x in (2, 4, 8): print(f"  gof > {x}: share of companions seen by period", pd.Series(F2[ok] > x).groupby(T, observed=True).mean().round(2).to_dict())
print("  orbits larger than the star:", pd.Series(ok).groupby(pd.cut(P, Pb, labels=lab), observed=True).mean().round(2).to_dict())
g = c[(c.n_good_rvs >= 2) & (c.std_v_rad >= 0) & (c.logg > 1.3)]; q, P, e, m2, ok = draw(g); n = np.minimum(q.n_good_rvs.values.astype(int), 40); b = np.nan_to_num(q.base.values); K = 40; t = r.uniform(size=(len(q), K)); t[:, 0], t[:, 1] = 0, 1; t = t * b[:, None]; m = np.arange(K)[None] < n[:, None]; y = np.where(m, rv(t, P, e, m2) + r.normal(size=t.shape) * .1, np.nan); sd = np.nanstd(y, axis=1, ddof=1); T = pd.cut(P[ok], Pb, labels=lab)
for x in (.5, 1): print(f"SDSS std > {x} km/s: share seen by period", pd.Series(sd[ok] > x).groupby(T, observed=True).mean().round(2).to_dict())
# SDSS giants in living clusters
f = "data/clusters/dr19/clusrv.parquet"
if not os.path.exists(f):
    import gctab as gt, healpy as hp; from astropy.io import fits
    h = fits.open("data/clusters/dr19/aspcap.fits", memmap=True)[2].data; C = ["gaia_dr3_source_id", "ra", "dec", "g_mag", "snr", "logg", "teff", "fe_h", "v_rad", "std_v_rad", "median_e_v_rad", "n_good_rvs", "min_mjd", "max_mjd", "pmra", "pmde", "gaia_v_rad", "gaia_e_v_rad"]; C = [x for x in C if x in h.names]; d = pd.DataFrame({x: np.asarray(h[x]).astype(h[x].dtype.newbyteorder("=")) for x in C}); d = d[(d.logg < 3.5) & d.fe_h.between(-1.8, -.6) & (d.gaia_dr3_source_id > 0) & (d.snr > 70)].sort_values("snr", ascending=False).drop_duplicates("gaia_dr3_source_id")
    k = gt.load(); sep = np.degrees(np.arccos(np.clip(hp.ang2vec(d.ra.values, d.dec.values, lonlat=True) @ hp.ang2vec(k.ra.values, k.dec.values, lonlat=True).T, -1, 1))); rt = np.degrees(np.arctan(k.rt.values / k.D.values / 1e3)); mem = (sep < np.maximum(rt, .2)[None]) & (np.hypot(d.pmra.values[:, None] - k.pmra.values[None], d.pmde.values[:, None] - k.pmdec.values[None]) < .8) & (np.abs(d.v_rad.values[:, None] - k.rv.values[None]) < 25); d["gc"] = np.where(mem.any(1), mem.argmax(1), -1); d[d.gc >= 0].to_parquet(f)
k = pd.read_parquet(f); k["base"] = k.max_mjd - k.min_mjd; k["feh"] = k.fe_h; k = k[(k.n_good_rvs >= 2) & (k.std_v_rad >= 0)]; c = c[(c.n_good_rvs >= 2) & (c.std_v_rad >= 0)]; L = lambda b: np.log10(np.maximum(b, 1)); X = lambda t: np.c_[t.logg / .25, t.feh / .25, np.log10(t.n_good_rvs) / .15, L(t.base) / .3]
def sdss(nm, s, c=c, k=8, dmax=1.5):
    D = ((X(s)[:, None] - X(c)[None]) ** 2).sum(-1); i = np.argsort(D, 1)[:, :k]; ok = np.sqrt(np.take_along_axis(D, i, 1)).mean(1) < dmax
    for T in (.5, 1, 2): e = (c.std_v_rad.values[i] > T).mean(1)[ok].sum(); n = int((s.std_v_rad.values[ok] > T).sum()); print(f"  {nm:26s} std > {T} km/s: {n} of {e:.1f} in {ok.sum()}, ratio {n/e:.2f} ({gamma.ppf(.025,max(n,1e-9))/e:.2f} to {gamma.ppf(.975,n+1)/e:.2f})")
if __name__ == "__main__":
    B = [-1, 1, 1.5, 2, 2.6, 3.5]; print("SDSS std > 1 km/s by log g, percent: controls", (100 * (c.std_v_rad > 1).groupby(pd.cut(c.logg, B)).mean()).round(1).tolist(), "clusters", (100 * (k.std_v_rad > 1).groupby(pd.cut(k.logg, B)).mean()).round(1).tolist(), k.groupby(pd.cut(k.logg, B)).size().tolist())
    sdss("cluster giants", k); sdss("cluster giants, log g > 1.3", k[k.logg > 1.3])
