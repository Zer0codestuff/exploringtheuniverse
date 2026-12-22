"""Goal 3: nitrogen-rich binaries. Cerium, carbon and other abundances (VizieR III/286), GALEX, orbits with Kepler fits -> data/clusters/nr/"""
import sys, os, io, subprocess, numpy as np, pandas as pd
sys.path[:0] = [".", "programs/clusters/src"]; from gdr4.tap import tap
s = pd.read_parquet("data/clusters/c1.parquet"); O = "data/clusters/nr/"; f = O + "ab.parquet"
if not os.path.exists(f):
    from b3spec_tsv import tsv
    u = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=III/286/catalog&-out.max=unlimited&-out=GaiaEDR3,SNREV,Teff,logg,[Ce/Fe],e_[Ce/Fe],f_[Ce/Fe],[C/Fe],e_[C/Fe],[N/Fe],e_[N/Fe],[O/Fe],[Na/Fe],[Al/Fe],[Mg/Fe],[Si/Fe],s_HRV,Nvis&[Fe/H]=-2.0..-0.5&logg=<4&[N/Fe]=>-1&Gmag=<16.2"
    subprocess.run(["curl", "-g", "-s", "-m", "1200", "-o", O + "ab.tsv", u]); a = tsv(O + "ab.tsv"); a = a.dropna(subset=["GaiaEDR3"]).sort_values("SNREV").drop_duplicates("GaiaEDR3", keep="last"); a["GaiaEDR3"] = a.GaiaEDR3.astype("int64"); a.to_parquet(f)
a = pd.read_parquet(f); print(len(a), a.columns.tolist()); m = s[["source_id", "dr3", "rich", "norm", "phot_g_mean_mag", "D", "vphi", "feh"]].merge(a, left_on="dr3", right_on="GaiaEDR3"); m.to_parquet(O + "ab_c1.parquet"); print(len(m), m["[Ce/Fe]"].notna().groupby(m.rich).agg(["sum", "size"]))
