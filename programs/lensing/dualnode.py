"""Tables of the node second-black-hole-does-not-light-up."""
import numpy as np, pandas as pd; O = "data/lensing/dual/"; Q = "data/lensing/qso/"; N = "nodes/second-black-hole-does-not-light-up/data/"; BL = r"^(DR\d+Q?|2QZ|2SLAQ|6QZ|LAMQ\d+|DESEDR)$"
S = pd.read_parquet(Q + "S.parquet"); S = S[S.z.between(1.5, 3.5) & (S.G < 20) & S.refn.astype(str).str.match(BL)]; print(len(S), S.source_id.nunique())
S[["source_id", "z", "G"]].round(dict(z=3, G=2)).to_csv(N + "quasars.csv.gz", index=False)
w = pd.read_csv(O + "wide_sel.csv"); w = w[w.refn.astype(str).str.match(BL)]; w["leak"] = w.leak.round(4)
w[["name", "refn", "z", "id1", "id2", "sep", "G1", "G2", "Gt", "dG", "still", "noinfo", "leak"]].round(dict(sep=6, G1=2, G2=2, Gt=3, dG=2)).sort_values("sep").to_csv(N + "wide_pairs.csv", index=False)
P = pd.read_csv("nodes/dark-matter-not-billion-sun-black-holes/pairs.csv"); p = P[P.counted.str.startswith("yes") & P.z.between(1.5, 3.5) & (P["sample"] == "spectroscopic")]; print(p.to_string()); p.drop(columns=["counted", "sample"]).to_csv(N + "close_pairs.csv", index=False)
