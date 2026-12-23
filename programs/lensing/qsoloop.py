"""Fits every downloaded epoch image of a list as it arrives (qsoimg.job), saving every 24 sources. usage: qsoloop.py list.csv out.csv [processes] ; ends when nothing new came for 15 minutes"""
import sys; A = sys.argv[1:]; sys.path[:0] = [".", "programs/lensing"]; import os, time, pandas as pd, multiprocessing as mp; sys.argv = ["x", "none", A[0], A[1]]
import qsoimg as Q
ex = lambda s: os.path.exists(f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet") and os.path.getsize(f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet") > 5000
if __name__ == "__main__":
    t = time.time(); done = set(pd.read_csv(A[1]).source_id) if os.path.exists(A[1]) else set(); tried = set(done)
    with mp.Pool(int(A[2]) if len(A) > 2 else 2) as p:
        while time.time() - t < 900:
            L = pd.read_csv(A[0]); J = [(int(s), k) for s, k in zip(L.source_id, L.kind) if s not in tried and ex(s)][:24]
            if not J: time.sleep(20); continue
            R = [r for r in p.imap(Q.job, J) if r]; tried |= {j[0] for j in J}; t = time.time()
            if R: O = pd.read_csv(A[1]) if os.path.exists(A[1]) else pd.DataFrame(); pd.concat([x for x in (O, pd.DataFrame(R)) if len(x)]).astype({"source_id": "int64"}).to_csv(A[1], index=False)
            print(time.strftime("%H:%M"), len(tried), flush=True)
