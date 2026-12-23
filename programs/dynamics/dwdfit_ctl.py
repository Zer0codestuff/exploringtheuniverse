"""Goal F control: the same search on 1,940 ordinary dwarfs within 100 pc (G 13.5 to 16). -> data/dynamics/dwd/ctl_data.parquet"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dwdfit as F; from multiprocessing import Pool
if __name__ == "__main__":
    d = pd.read_parquet(F.D + "ctl.parquet"); d = d[d.source_id.map(F.has)]
    with Pool(3) as p: R = [y for x in p.imap_unordered(F.one, [(int(i), g, "data", 1) for i, g in zip(d.source_id, d.g)], chunksize=8) for y in x]
    pd.DataFrame(R).to_parquet(F.D + "ctl_data.parquet"); print("done", len(R))
