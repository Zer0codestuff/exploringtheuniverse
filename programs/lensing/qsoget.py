"""Epoch astrometry and photometry of a list of quasars from DataLink (list file, column source_id)."""
import sys, time; sys.path.insert(0, "."); import pandas as pd; from gdr4 import epochs; from concurrent.futures import ThreadPoolExecutor
L = pd.read_csv(sys.argv[1]).source_id.tolist(); t = time.time(); J = [(p, L[i:i + 25]) for i in range(0, len(L), 25) for p in (sys.argv[2].split(",") if len(sys.argv) > 2 else ("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"))]
def one(j):
    for a in range(4):
        try: epochs.fetch(j[1], j[0], chunk=25); return
        except Exception as e: print(j[0], str(e)[:150], flush=True); time.sleep(60)
with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 4) as p:
    for i, _ in enumerate(p.map(one, J)): print(i + 1, len(J), round(time.time() - t), flush=True)
