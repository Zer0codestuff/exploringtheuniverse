"""bhwide.prof for the 100 pc sample: every star with a_9p/plx > 0.1 AU/yr^2 and F > 0.7 in my own fits, DPAC solution or not."""
import bhwide as B, pandas as pd, numpy as np, time, sys
d = pd.read_parquet(B.C.ROOT + "/data/dynamics/vol/sum.parquet"); d = d[(d.sg > 15) & (d.sg > 15) & (d.aau > float(sys.argv[1])) & (d.F > float(sys.argv[2]))]; t = time.time()
q = pd.DataFrame([B.one((int(r.source_id), r.raw_g_mean_mag, r.parallax, 0)) for r in d.itertuples()]); q = q.merge(d[["source_id", "aau", "F", "sg", "acc", "ms", "plx"]].rename(columns=dict(plx="plx7")), on="source_id"); q.to_parquet(B.D + "vol_fit_%s_%s.parquet" % tuple(sys.argv[1:3]))
print(len(q), "%.0fs" % (time.time() - t)); print(q.sort_values("Amin", ascending=False)[["source_id", "G", "plx", "plxo", "aau", "F", "n", "jit", "floor", "red", "P", "e", "A", "Amin", "Pmin", "acc", "ms"]].head(30).round(2).to_string())
