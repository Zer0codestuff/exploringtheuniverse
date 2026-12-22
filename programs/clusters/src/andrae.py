"""XP metallicities (Andrae, Rix & Chandra 2023, vetted giants, DR3 ids) for the cluster and field giants, matched by position (0.3 arcsec, after moving DR4 J2017.5 to J2016.0) -> data/clusters/andrae.parquet"""
import numpy as np, pandas as pd, pyarrow.csv as pv, pyarrow as pa, pyarrow.compute as pc, sys
sys.path.insert(0, "programs/clusters/src"); import bulk
p = pd.read_parquet("data/clusters/props.parquet", columns=["source_id"]).source_id.unique(); m = bulk.get("Cross_match/Dr3Neighbourhood", p, None); print(m.columns.tolist()); print(m.head(3).to_string()); m.to_parquet("data/clusters/dr3nb.parquet")
a = [c for c in m.columns if "dr3" in c and "source" in c][0]; I = pa.array(np.unique(m[a].values)); O = []
r = pv.open_csv("data/clusters/andrae/table_2_catwise.csv.gz", read_options=pv.ReadOptions(block_size=2 ** 26))
for b in r: b = b.filter(pc.is_in(b["source_id"], value_set=I)); O.append(b) if b.num_rows else None
d = pa.Table.from_batches(O).to_pandas(); d.to_parquet("data/clusters/andrae.parquet"); print(len(d), "of", len(p)); print(d.describe().T.to_string())
