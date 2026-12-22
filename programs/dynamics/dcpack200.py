"""Tables of the 100 to 200 pc extension for nodes/dark-companions-100pc"""
import sys, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dcfinal as F; N = "nodes/dark-companions-100pc/"
d = pd.read_parquet(F.D + "final200.parquet"); h = set(pd.read_parquet(F.D + "held_an.parquet").source_id); d["in_heldout"] = d.source_id.isin(h); c = ["source_id", "ra", "dec", "G", "bp_rp", "plxo", "M1", "n", "sg", "jit", "red", "P", "e", "A", "Amin", "m2", "dGK", "fluxratio", "yr", "Ad", "significance", "ok", "meas", "pd", "dark", "in_heldout"]
d[c].rename(columns=dict(plxo="parallax", sg="dlnL_curvature", m2="M2_if_dark", dGK="K_excess", yr="P_dr4", Ad="A_dr4", pd="p_dark", meas="A_measured")).round(4).to_csv(N + "orbits_200pc.csv", index=False)
m = pd.read_parquet(F.D + "dcmock200.parquet"); m = m[m.P0.notna()]; m[["M1", "M2", "P0", "e0", "plx", "G", "dl", "jit", "red", "P", "e", "A", "Amin"]].round(4).to_csv(N + "injections_200pc.csv.gz", index=False); print(len(d), len(m), d.dark.sum())
