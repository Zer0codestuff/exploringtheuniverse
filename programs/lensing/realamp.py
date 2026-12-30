import sys, os; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, qsoimg as Q, qsoinj as I; from multiprocessing import Pool
D = "data/lensing/qso/"; T = np.load(D + "lsf.npz")["T"]
def f(s):
    if not I.ex(s): return None
    d = Q.read(s)
    if not d: return None
    q = Q.Src(d, T); return s, q.nt, I.amp(q)[0]
if __name__ == "__main__":
    m = pd.read_parquet(D + "match.parquet").drop_duplicates("source_id").set_index("source_id"); h = pd.read_csv("nodes/gaia-dr4-quasar-pairs-hubble-check/data/hubble_gaia_table.csv").set_index("gaia_source_id"); g = pd.concat([pd.read_csv(D + x) for x in ("img.csv", "img4.csv", "img7.csv")]).drop_duplicates("source_id").set_index("source_id"); l = pd.read_csv("data/lensing/realdbl/list2.csv").set_index("source_id")
    ids = list(dict.fromkeys(list(h.index) + list(l.index[l.image]) + [s for s in g.index if s in m.index]))
    with Pool(3) as p: R = [r for r in p.imap_unordered(f, ids, chunksize=4) if r]
    o = pd.DataFrame(R, columns=["source_id", "nt", "own"]).set_index("source_id"); o["table"] = m.ipd_gof_harmonic_amplitude.reindex(o.index); o["G"] = m.raw_g_mean_mag.reindex(o.index); o["hub"] = h.hubble_pair.reindex(o.index); o["hsep"] = h.hubble_sep_mas.reindex(o.index); o["hf"] = h.hubble_share_F625W.reindex(o.index); o = o.join(g[["pair", "blur", "sep", "f", "rchi"]]); o.to_csv("data/lensing/realdbl/amp.csv"); print(len(o))
    a = o[(o.hub == False) & o.table.notna()]; print("Hubble singles: n", len(a), "table", a.table.quantile([.5, .9]).round(3).tolist(), "own", a.own.quantile([.5, .9]).round(3).tolist()); print(o[o.hub == True].round(3).to_string())
    c = o[(o.pair > 150) & (o.pair - o.blur > 50) & (o.rchi < 2) & (o.f > .2) & o.table.notna()]; print("clean image pairs in the quasar lists:", len(c)); print(c.sort_values("sep")[["G", "table", "own", "sep", "f", "pair"]].round(2).to_string())
