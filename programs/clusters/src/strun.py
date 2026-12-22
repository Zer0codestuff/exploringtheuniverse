"""Streams, step 3: frozen companion statistic with injections for stream stars and matched halo field stars. strun.py nproc -> data/clusters/st/wide.parquet"""
import sys, numpy as np, pandas as pd
sys.path[:0] = ["programs/clusters/src", "programs/allsky"]; import ocwide as W; from concurrent.futures import ProcessPoolExecutor
def sel():
    s = pd.read_parquet("data/clusters/st/stars.parquet"); t = pd.read_csv("data/clusters/st/streams.csv").set_index("sid"); a = s[s.role == 1].drop_duplicates("source_id").copy(); a["D"] = a.sid.map(t.D); a["MG"] = a.G0 - 5 * np.log10(a.D * 100); a = a[a.nt >= 40]; c = s[(s.role == 0) & ~s.source_id.isin(a.source_id)].sample(frac=1, random_state=2).drop_duplicates("source_id"); c["D"] = 1 / (c.plx + .035); used = np.zeros(len(c), bool); K = []
    a["evolved"] = a.MG < 2.8
    for x in a[~a.evolved].itertuples():
        j = np.flatnonzero(((c.g - x.g).abs() < .3) & ((c.nueff - x.nueff).abs() < .03) & (np.log(c.D / x.D).abs() < .35) & ~used)[:12]; used[j] = True; K.append(c.iloc[j].assign(sid=x.sid, m=x.source_id))
    return a, pd.concat(K)
if __name__ == "__main__":
    a, c = sel(); print("stream stars", len(a), "evolved", a.evolved.sum(), "unevolved", (~a.evolved).sum(), "controls", len(c), flush=True); G = []
    for z, ni in ((a, 16), (c, 5)): z = z.assign(plx=1 / z.D - .035, ID=z.sid.astype(int)); G += [(n, g, 1, ni) for n, g in z.groupby("file")]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: d = pd.concat(ex.map(W.job, G, chunksize=8))
    d.to_parquet("data/clusters/st/wide.parquet"); a.to_parquet("data/clusters/st/sel_a.parquet"); c.to_parquet("data/clusters/st/sel_c.parquet"); print("DONE", len(d))
