"""Flux scale of the residual images from known resolved DR4 pairs (nss_resolved_pair, separation 0.15 to 1.2 arcsec, primary with an image): aperture flux at the catalogued place against the catalogued secondary flux."""
import glob, os, sys, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), "."]
import resimg as R, resbulk as B; from gdr4.tap import tap_async
if not os.path.exists("data/dynamics/imgcal_pairs.parquet"):
    d = pd.concat([pd.read_parquet(f, columns=["source_id", "source_id_secondary", "separation", "parallax"]) for f in glob.glob("data/dynamics/wb/rpair_12_*.parquet") if "007" not in f]); d["sep"] = d.separation * (1 if d.separation.max() > 100 else 1000)
    ix = pd.read_parquet(B.IDX, columns=["source_id"]).source_id; d = d[d.source_id.isin(ix) & (d.sep < 1300)].drop_duplicates("source_id"); print("pairs with an image", len(d), d.sep.describe().round(0).to_dict()); d = d.sample(min(len(d), 1500), random_state=1); ids = np.r_[d.source_id, d.source_id_secondary]; q = []
    for k in range(0, len(ids), 500): q.append(tap_async("select source_id,ra,dec,phot_g_mean_mag,phot_g_mean_flux,ruwe from gaiadr4.gaia_source where source_id in (%s)" % ",".join(map(str, ids[k:k + 500])), poll=2, verbose=False))
    g = pd.concat(q).drop_duplicates("source_id").set_index("source_id"); d = d.join(g.add_suffix("1"), on="source_id").join(g.add_suffix("2"), on="source_id_secondary"); d.to_parquet("data/dynamics/imgcal_pairs.parquet")
d = pd.read_parquet("data/dynamics/imgcal_pairs.parquet").dropna(subset=["phot_g_mean_mag2", "ra2"]); d["dG"] = d.phot_g_mean_mag2 - d.phot_g_mean_mag1; print(len(d), d.dG.describe().round(2).to_dict()); B.fetch(d.source_id.tolist(), 3); o = []
for r in d.itertuples():
    z = R.get(r.source_id)
    if z is None: continue
    X, Y = (r.ra2 - r.ra1) * 3.6e6 * np.cos(np.radians(r.dec1)), (r.dec2 - r.dec1) * 3.6e6; D = np.hypot(R.DX - X, R.DY - Y); q = np.hypot(R.DX + X, R.DY + Y); f = z["f"]; k = D < 90
    if np.hypot(X, Y) > 1200: continue
    j = np.argmax(np.where(D < 150, f, -1e9)); F = 10 ** (.4 * (25.6874 - r.phot_g_mean_mag2)); w = np.where(D < 120, np.clip(f, 0, None), 0)
    o.append((r.source_id, np.hypot(X, Y), r.dG, r.phot_g_mean_mag1, F, f.flat[j], *[f[D < a].sum() for a in (60, 90, 120, 180, 250)], (w * R.DX).sum() / w.sum() - X, (w * R.DY).sum() / w.sum() - Y, f[q < 90].sum()))
o = pd.DataFrame(o, columns="source_id sep dG G1 F2 peak a60 a90 a120 a180 a250 dx dy opp".split()); o.to_parquet("data/dynamics/imgcal.parquet")
for c in ("peak", "a90", "a120", "a180", "a250"): o["r_" + c] = o[c] / o.F2
b = pd.cut(o.sep, [100, 200, 250, 300, 400, 600, 1200]); print(o.groupby(b, observed=True)[["dG", "r_peak", "r_a90", "r_a120", "r_a180", "r_a250", "dx", "dy"]].median().round(3).assign(n=o.groupby(b, observed=True).size()).to_string()); print(o[["r_a90", "r_a180"]].quantile([.05, .16, .5, .84, .95]).round(3))
