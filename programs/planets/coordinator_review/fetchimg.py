import sys, time, pandas as pd; sys.path.insert(0, '.')
from gdr4 import epochs
ids = pd.read_csv('nodes/hidden-pair-of-brown-dwarfs/data/files.csv').source_id.tolist(); t = time.time()
for k in range(0, len(ids), 16):
    r = epochs.fetch(ids[k:k + 16], 'EPOCH_IMAGE'); print(k, len(r), round(time.time() - t), flush=True)
d = r[list(r)[0]]; print(d.shape); print(d.iloc[0].astype(str).str.slice(0, 160).to_string())
