"""Raw epochs for every quality pair not yet covered (any acceleration), fixed before unblinding. Usage: wb_epochall.py NPROC"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import cdnraw as C, wb_mock2 as M
c = M.quality(pd.read_parquet(C.ROOT + "/data/dynamics/wb_cat.parquet")).sort_values("lg"); c = pd.concat([c[c.lg < -9], c[c.lg >= -9].sample(frac=1, random_state=2)]); i = np.r_[c.source_id1, c.source_id2].reshape(2, -1).T.ravel()
if __name__ == "__main__":
    for a in range(0, len(i), 4000): C.fetch(i[a:a + 4000], int(sys.argv[1]))
    print("ALL DONE", flush=True)
