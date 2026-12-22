"""Parallel cached epoch download. usage: pfetch.py ids.csv PRODUCT [threads] [chunk]"""
import sys; sys.path.insert(0, '.')
import os, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from gdr4 import epochs


def pfetch(ids, product='EPOCH_ASTROMETRY', threads=4, chunk=50, verbose=True):
    d = os.path.join(epochs.CACHE, product); os.makedirs(d, exist_ok=True)
    todo = [int(i) for i in ids if not os.path.exists(f'{d}/{int(i)}.parquet')]
    parts = [todo[k:k + chunk] for k in range(0, len(todo), chunk)]
    def go(k):
        try:
            epochs.fetch(parts[k], product)
        except Exception as e:
            print('FAIL', k, str(e)[:200], flush=True); return
        if verbose: print(f'{product} {k+1}/{len(parts)}', flush=True)
    with ThreadPoolExecutor(threads) as ex: list(ex.map(go, range(len(parts))))


if __name__ == '__main__':
    a = sys.argv
    pfetch(pd.read_csv(a[1]).source_id.values, a[2], int(a[3]) if len(a) > 3 else 4, int(a[4]) if len(a) > 4 else 50)
