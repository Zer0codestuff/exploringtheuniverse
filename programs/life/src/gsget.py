"""Epoch RVS spectra from the bulk golden sample (stars of the sample only), saved in the cache of gdr4.epochs. gsget.fetch(ids) -> missing ids."""
import os, sys, json, numpy as np, pandas as pd, rvsio as R
sys.path.insert(0, R.ROOT); sys.path.insert(0, R.ROOT + "/programs/allsky")
import remote as RR
from gdr4 import epochs as E
DIR = E.CACHE + "/EPOCH_SPECTRUM_RVS/"; os.makedirs(DIR, exist_ok=True)
FL = pd.read_parquet(R.D + "files_gsrvs.parquet"); FL["reg"] = FL.key.str.extract(r"region=([^/]+)")[0]; FL = FL.sort_values("key").reset_index(drop=True)
IDX = R.D + "gsrvs_index.json"; IX = json.load(open(IDX)) if os.path.exists(IDX) else {}
COLS = ["source_id", "transit_id", "flux", "flux_error", "obs_time_rv", "combined_ccds", "deblended_ccds", "combined_ccd_in_index", "index", "normalisation_method", "is_contaminated"]
REGS = set(FL.reg)

def region(sid):
    """Name = base pixel (one hex digit) and base-4 digits of the HEALPix index, as deep as the archive splits it."""
    h = int(sid) >> 35                                                       # level 12
    s = "%X" % (h >> 24) + "".join(str((h >> (2 * (11 - k))) & 3) for k in range(12))
    for n in range(1, 14):
        if s[:n] in REGS: return s[:n]
    return None

def groups(i):
    k = FL.key[i]
    if k not in IX:
        f, p = RR.footer(RR.CDN + k, FL["size"][i]); md = p.metadata; o = []
        c = [md.row_group(0).column(q).path_in_schema for q in range(md.num_columns)].index("source_id")
        for g in range(md.num_row_groups):
            s = md.row_group(g).column(c).statistics; o.append([str(s.min), str(s.max)])
        IX[k] = o
    return [(int(a), int(b)) for a, b in IX[k]]

def find(sid):
    """All (file, row group) that can hold the source; files of a region are sorted by source_id."""
    r = region(sid)
    if r is None: return []
    n = FL.index[FL.reg == r].to_numpy(); lo, hi = 0, len(n) - 1; out = []
    while lo < hi:
        m = (lo + hi) // 2
        if groups(n[m])[-1][1] < sid: lo = m + 1
        else: hi = m
    for i in n[lo:lo + 3]:
        g = groups(i)
        if g[0][0] > sid: break
        out += [(i, q) for q, (a, b) in enumerate(g) if a <= sid <= b]
    return out

def fetch(ids, verbose=False):
    miss = []; plan = {}
    for s in map(int, ids):
        if os.path.exists(f"{DIR}{s}.parquet"): continue
        w = find(s)
        for x in w: plan.setdefault(x, []).append(s)
        if not w: miss.append(s)
    json.dump(IX, open(IDX, "w")); got = {}
    for n, ((i, g), ss) in enumerate(sorted(plan.items())):
        k = FL.key[i]; f, p = RR.footer(RR.CDN + k, FL["size"][i])
        for a, b in RR.spans(p.metadata, COLS, [g]): f.add(a, RR.rng(RR.CDN + k, a, b))
        T = p.read_row_group(g, columns=COLS); sid = T["source_id"].to_numpy()
        for s in ss:
            q = np.nonzero(sid == s)[0]
            if len(q):
                x = T.slice(q[0], q[-1] - q[0] + 1).to_pandas().query("source_id==@s").copy()
                for c in x.columns:                                          # real copies: views would keep the whole row group in memory
                    if x[c].dtype == object: x[c] = [np.array([] if v is None else v, dtype=float).ravel() for v in x[c]]
                got.setdefault(s, []).append(x)
        del T, f, p
        if verbose: print(n, len(plan), k.split("/")[-1], g, ss, flush=True)
    for s, v in got.items(): pd.concat(v).reset_index(drop=True).to_parquet(f"{DIR}{s}.parquet")
    return miss + [s for v in plan.values() for s in v if s not in got]
if __name__ == "__main__":
    print("missing", fetch([int(a) for a in sys.argv[1:]], True))
