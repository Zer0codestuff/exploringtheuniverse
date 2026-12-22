"""Synthetic U, B, V, R, I and other bands from the DR4 XP spectra (Photometry/SyntheticPhotometryGspc) for all cluster and field giants -> data/clusters/gspc.parquet"""
import sys, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import bulk
ids = pd.read_parquet("data/clusters/ap_ApRvs.parquet", columns=["source_id"]).source_id.values
d = bulk.get("Photometry/SyntheticPhotometryGspc", ids, None, nt=5); d.to_parquet("data/clusters/gspc.parquet"); print(d.columns.tolist()); print(d.describe().T.iloc[:, [0, 1, 5]].to_string())
