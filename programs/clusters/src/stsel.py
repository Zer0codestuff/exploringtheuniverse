"""Streams: members of the STREAMFINDER atlas (Ibata+ 2024, IOP machine readable table) brighter than G = 16, matched by position to the all-sky store."""
import re, sys, glob, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src", "programs/allsky"]
def atlas():
    L = [l.split() for l in open("data/clusters/st/t1_mrt.txt") if re.match(r"\s*\d{15,}", l)]; d = pd.DataFrame(L, columns="dr3 ra dec plx pmra pmdec G0 c0 rv erv rrv sid".split()).astype(float); d["dr3"] = [int(x[0]) for x in L]; d["sid"] = d.sid.astype(int); return d
def table():
    R = []
    for l in open("data/clusters/lit/ib/Gaia_DR3Streams.tex"):
        p = [x.strip().rstrip("\\").strip() for x in l.split("&")]
        if len(p) >= 11 and re.match(r"^\d+$", p[0]): R.append(p[:11])
    return pd.DataFrame(R, columns="sid name det a0 apol dpol n nrv mass feh ref".split()).astype({"sid": int})
if __name__ == "__main__":
    d = atlas(); t = table(); b = d[d.G0 < 16].groupby("sid").agg(n16=("G0", "size"), rv16=("erv", lambda x: (x < 300).sum()), plx=("plx", "median"), red=("c0", lambda x: (x > .8).sum())); t = t.merge(b, left_on="sid", right_index=True, how="left"); print(len(d), len(t), b.n16.sum(), b.rv16.sum()); print(t.drop(columns=["det","ref","a0","apol","dpol"]).to_string())
