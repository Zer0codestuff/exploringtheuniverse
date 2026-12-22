"""Visit-noise likelihood of final_a.py for the looser tier 2 (cuts_v2.py): final2.py real|mirror nproc [dir] -> data/lensing/final2_<kind>[_tag].parquet. Resumes from the partial file."""
import os, sys, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import cuts_a, cuts_v2, final_a, glob
if __name__ == "__main__":
    kind, n = sys.argv[1], int(sys.argv[2]); D = sys.argv[3] if len(sys.argv) > 3 else "ja20"; tag = "" if D == "ja20" else "_" + D; s = "p" if kind == "real" else "m"; out = f"{R}/data/lensing/final2_{kind}{tag}.parquet"
    d = pd.concat([pd.read_parquet(f) for f in glob.glob(f"{R}/data/lensing/{D}/*.parquet")], ignore_index=True); d = d[cuts_v2.tier2(cuts_v2.feats(d, s)) if D == "ja20" else cuts_v2.tier3(d, s)]; old = pd.read_parquet(out) if os.path.exists(out) else pd.DataFrame(dict(source_id=np.array([], np.int64))); d = d[~d.source_id.isin(old.source_id)]; print(kind, "to do", len(d), "done before", len(old), flush=True); T = time.time(); r = []
    J = [(int(x["source_id"]), x["file"], int(x["i"]), [x[s + "_t0"], np.log(x[s + "_tE"]), x[s + "_u0"], x[s + "_phi"], np.log(x[s + "_piE"])], x[s + "_noise"] * max(1., (x[s + "_cp"] / (x["nph"] - 4)) ** .5), 1 if s == "p" else -1) for x in d.to_dict("records")]
    def save(): x = pd.concat([old, pd.DataFrame([z for z in r if z])], ignore_index=True); x["ok"] = final_a.ok(x); x.to_parquet(out); return x
    with mp.get_context("spawn").Pool(n) as p:
        for k, z in enumerate(p.imap_unordered(final_a.real, J)):
            r.append(z)
            if k % 30 == 29: x = save(); print(k + 1, "pass", int(x.ok.sum()), f"{time.time()-T:.0f} s", flush=True)
    x = save(); print(kind, "DONE", len(x), "pass", int(x.ok.sum()), f"{time.time()-T:.0f} s")
