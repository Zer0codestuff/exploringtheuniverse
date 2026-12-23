"""Collector: every 20 minutes collect + vet, then epoch RVS spectra of all lone peaks and the 300 strongest lone dips (null), first from the bulk golden sample, then DataLink."""
import os, sys, time, gc, pandas as pd, rvsio as R, vet, gsget
sys.path.insert(0, R.ROOT)
from gdr4 import epochs as E
bad = {}
def T(): return time.strftime("%H:%M")
while True:
    try:
        d = vet.run(); q = vet.lone(d); q = q.sort_values("S1", key=abs, ascending=False)
        c = q[(q.sgn > 0)].source_id.drop_duplicates().tolist() + q[(q.sgn < 0) & (q.sn < 30)].source_id.drop_duplicates().tolist()[:300]
        todo = [i for i in c if not os.path.exists(f"{gsget.DIR}{i}.parquet")]; print(T(), "L1", len(d), "lone", len(c), "todo", len(todo), flush=True); miss = []
        for k in range(0, len(todo), 40): miss += gsget.fetch(todo[k:k + 40])
        miss = [i for i in miss if bad.get(i, 0) < 4]; print(T(), "not in golden sample", len(miss), flush=True)
        for k in range(0, min(len(miss), 200), 4):
            p = miss[k:k + 4]
            try: E.fetch(p, "EPOCH_SPECTRUM_RVS", chunk=4, retries=1)
            except Exception as x:
                for i in p: bad[i] = bad.get(i, 0) + 1
                print(T(), "DataLink fail", str(x)[:80].replace("\n", " "), flush=True); time.sleep(30)
    except Exception as x: print(T(), repr(x)[:300], flush=True)
    time.sleep(1200)
