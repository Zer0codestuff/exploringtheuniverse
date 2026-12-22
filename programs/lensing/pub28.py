"""Public ground light curves of the 28 published dark-lens candidates (arXiv:2612.06217): ZTF for dec > -30, ASAS-SN for G < 17. Order: events cut by the DR4 time span first, then long ones.
Files as in ground_auto.py (data/lensing/auto/<source_id>/). pub28.py get | table"""
import os, sys; os.environ.setdefault("NASN", "6"); os.environ.setdefault("NZTF", "20"); sys.path[:0] = ["programs/lensing", "."]
import ground_auto as A, pandas as pd, numpy as np, glob, json
b = pd.read_csv("data/lensing/pub28.csv"); b = b.assign(k=-(b.trunc * 10 + b.tE)).sort_values("k")
if sys.argv[1] == "get":
    n = A.NASN
    for x in b.itertuples():
        if x.dec < -30 and x.g > 17: continue
        A.NASN = n if x.g < 17 else -1
        try: A.fetch(x.source_id)
        except Exception as e: print(x.source_id, "failed", repr(e)[:200], flush=True)
else:
    for x in b.itertuples():
        o = f"{A.O}/{x.source_id}"; r = []
        for f in glob.glob(f"{o}/ztf_{x.source_id}.json"):
            for k, v in json.load(open(f)).items(): m = v["meta"]; L = v["lc"]; t = [q["mjd"] for q in L]; r.append("%s %d (%.2f to %.2f)" % (m["filter"], len(L), 2000 + (min(t) - 51544.5) / 365.25, 2000 + (max(t) - 51544.5) / 365.25))
        for f in glob.glob(f"{o}/asn_{x.source_id}.csv"): r.append("ASAS-SN %d lines" % sum(1 for _ in open(f)))
        print(x.source_id, "G %.2f tE %.0f d t0 %.2f %s" % (x.g, x.tE * 365.25, x.t0y, "CUT" if x.trunc else ""), "|", "; ".join(r) or "none")
