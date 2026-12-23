"""How strong a transmitter the L1 search would have seen: joins finished star files with parallaxes (stars within 1 kpc with a valid velocity)."""
import glob, numpy as np, pandas as pd, rvsio as R, limits as M
P = pd.read_parquet(R.D + "plx.parquet"); P = P[P.parallax_over_error > 5].set_index("source_id")[["parallax", "external_apparent_grvs"]]
out = []; n = 0
for f in glob.glob(R.D + "out/star/*.parquet"):
    s = pd.read_parquet(f, columns=["source_id", "nccd", "sn", "flag", "chi"]); n += len(s); s = s[(s.nccd >= 12) & ((s.flag & 1) == 0) & (s.sn > 0)]
    out.append(s.join(P, on="source_id", how="inner"))
s = pd.concat(out); s["d"] = 1000 / s.parallax; s["F"] = M.flux_limit(s.external_apparent_grvs.astype(float), s.nccd.astype(float)); s["Pw"] = M.power(s.F, s.d)
s.to_parquet(R.D + "power.parquet"); print("spectra searched", n, "with distance < 1 kpc", len(s))
for a, b in ((0, 25), (25, 50), (50, 100), (100, 200), (200, 500), (500, 1000)):
    q = s[(s.d >= a) & (s.d < b)]; print(a, b, len(q), "power [kW] 10/50/90 %:", np.round(np.percentile(q.Pw, [10, 50, 90]) / 1e3, 1))
for p in (1e4, 1e5, 1e6, 1e7, 1e8): print(f"stars with limit below {p/1e6} MW:", (s.Pw < p).sum())
