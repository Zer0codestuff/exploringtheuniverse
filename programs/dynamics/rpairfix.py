"""Repair of a truncated input (found 2026-12-22): rpair_12_007 stopped at the 50,000-row anonymous limit, so the resolved-pair veto missed 95% of base pixel 7.
pull K : re-pull twelfth K of base pixel 7.   refit : apply the completed veto to the published pair table and repeat the primary fit. Writes nothing into the node package."""
import os, sys, glob, numpy as np, pandas as pd
R = os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")); sys.path[:0] = [R, R + "/programs/dynamics"]
if sys.argv[1] == "pull":
    from gdr4.tap import tap_async
    k = int(sys.argv[2]); e = [int((7 + i / 12) * 4**12) * 2**35 for i in range(13)]
    d = tap_async(f"select source_id,source_id_secondary,separation_au,parallax,solution_type from gaiadr4.nss_resolved_pair where source_id>={e[k]} and source_id<{e[k+1]} and parallax>3.8", poll=3, maxwait=800); print(k, len(d)); assert len(d) < 50000; d.to_parquet(f"{R}/data/dynamics/rpairfix/{k:02d}.parquet"); sys.exit()
c = pd.read_csv(R + "/nodes/wide-binaries-epoch-vetoed/pairs.csv.gz"); r = pd.concat(pd.read_parquet(f) for f in glob.glob(R + "/data/dynamics/rpairfix/*.parquet")).drop_duplicates(["source_id", "source_id_secondary"]); old = pd.read_parquet(R + "/data/dynamics/wb/rpair_12_007.parquet")
print("base pixel 7: complete", len(r), "previously", len(old), "of which contained", old.merge(r, on=["source_id", "source_id_secondary"]).shape[0])
k = ["source_id", "source_id_secondary", "separation_au"]; r = pd.concat([r[k], r.rename(columns=dict(source_id="source_id_secondary", source_id_secondary="source_id"))[k]]); bad = np.zeros(len(c), bool)
for me, ot in (("source_id1", "source_id2"), ("source_id2", "source_id1")):
    m = pd.DataFrame(dict(source_id=c[me], ot=c[ot], s=c.s, i=np.arange(len(c)))).merge(r, on="source_id"); bad[m.i[(m.source_id_secondary != m.ot) & (m.separation_au < .5 * m.s)].unique()] = True
print("pairs", len(c), "in base pixel 7", int(((c.source_id1 // 2**59 == 7)).sum()), "newly vetoed: all", bad.sum(), "C2", int((bad & c.C2).sum()), "lowest bin C2", int((bad & c.C2 & (c.lg < -10)).sum())); np.save(R + "/data/dynamics/rpairfix/bad.npy", bad)
import wbfit as F, wbtrip as Tr, wb_mock2 as M
os.chdir(R); T = F.binaries(); z = np.load(Tr.D + "wbtt_inj.npz")
for lab, g in (("as published", ~bad | bad), ("completed veto", ~bad)):
    q = c[g & c.C2 & (c.x < 5)]; a = M.fit(q.x.values, q.psi.values, q.sig.values, q.lg.values, T, z["T"][1], z["S"][1]); print(lab, len(q), " ".join("%.3f [%.3f,%.3f]" % (x["gamma"], x["lo"], x["hi"]) for x in a), "A=%.3f [%.3f,%.3f] dlnL=%.1f" % (a[0]["A"], a[0]["Alo"], a[0]["Ahi"], a[0]["Adl"]), flush=True)
