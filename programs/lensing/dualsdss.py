"""Do ground-based quasar surveys lose close pairs? Gaia DR4 star pairs (combined G 17 to 20, fainter one > 20% of the light) at high latitude: does SDSS see one point source, an extended source or two objects?"""
import sys; sys.path.insert(0, "."); import io, os, time, requests, numpy as np, pandas as pd; from scipy.spatial import cKDTree; from gdr4 import tap; O = "data/lensing/dual/"
def sdss(a):
    f = f"{O}sdss_{a}.parquet"
    if not os.path.exists(f):
        r = requests.get("https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch", params=dict(cmd=f"select ra,dec,type,psfMag_i as i,clean from PhotoPrimary where ra between {a} and {a + 10} and dec between 30 and 33 and psfMag_i between 14 and 21.5", format="csv"), timeout=300); pd.read_csv(io.StringIO(r.text), comment="#").to_parquet(f + ".tmp"); os.replace(f + ".tmp", f); time.sleep(5)
    return pd.read_parquet(f)
T = []
for a in range(140, 240, 10):
    s = sdss(a); g = pd.concat([tap.tap_async(f"select ra, dec, phot_g_mean_mag as g from gaiadr4.gaia_source where ra between {b} and {b + 5} and dec between 30 and 33", verbose=False) for b in (a, a + 5)]).dropna(); c = np.cos(np.radians(31.5)) * 3600
    X = np.c_[g.ra * c, g.dec * 3600]; ij = cKDTree(X).query_pairs(2.5, output_type="ndarray"); G = g.g.values; d = np.hypot(*(X[ij[:, 0]] - X[ij[:, 1]]).T); w = 10 ** (-.4 * G[ij]); gt = -2.5 * np.log10(w.sum(1)); f = w.min(1) / w.sum(1); k = (f > .2) & (gt < 20) & (gt > 17) & (d > .15); P = (X[ij[k, 0]] * w[k, :1] + X[ij[k, 1]] * w[k, 1:]) / w[k].sum(1)[:, None]
    S = cKDTree(np.c_[s.ra * c, s.dec * 3600]); D, j = S.query(P); n = np.array([len(q) for q in S.query_ball_point(P, 2.)]); T.append(pd.DataFrame(dict(sep=d[k], gt=gt[k], f=f[k], off=D, type=s.type.values[j], n=n))); print(a, len(s), len(g), k.sum(), flush=True)
T = pd.concat(T, ignore_index=True); T.to_csv(O + "sdss_pairs.csv", index=False); T["b"] = pd.cut(T.sep, [.15, .3, .5, .7, .9, 1.1, 1.3, 1.5, 1.9, 2.5]); T = T[T.off < 1.5]; print(T.groupby("b", observed=False).agg(n=("sep", "size"), one_point=("type", lambda v: ((v == 6) & (T.loc[v.index, "n"] == 1)).mean() if len(v) else np.nan), nearest_is_point=("type", lambda v: (v == 6).mean()), two=("n", lambda v: (v > 1).mean())).round(2).to_string())
