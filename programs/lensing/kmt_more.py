"""Add KMTNet events (2016 to 2019) without OGLE counterpart to the target list and rebuild the DataLink priority list (same rules as ogle_more.py)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ogle, ogle_more; R = ogle.R
K = pd.read_parquet(R + "/data/kmt/list.parquet"); s = K.rest.str.split(expand=True); n = lambda c: pd.to_numeric(s[c], errors="coerce")
K["t0"], K["tE"], K["u0"], K["Is"], K["Ibl"], K["I0"] = n(0) + 2450000, n(1), n(2), n(3), n(4), n(5); K = K.rename(columns=dict(ra="rad", de="ded")); K["t"] = (K.t0 - 2457936.875) / 365.25; K["fbl"] = (10 ** (-.4 * (K.Is - K.Ibl))).clip(.02, 1)
M = pd.read_parquet(R + "/data/kmt/match.parquet"); K = K[K.ev.str[4:8].isin(["2016", "2017", "2018", "2019"]) & ~K.ev.isin(M.kmt) & (K.tE > 25) & (K.Ibl < 18.5) & (K.u0 < 2)].drop(columns="star").reset_index(drop=True); print("KMT only", len(K))
c = R + "/data/kmt/gaia.parquet"
if not os.path.exists(c): g = ogle.bulk_cone(K.rad.values, K.ded.values, 1., 1); g.merge(K, left_on="j", right_index=True).to_parquet(c)
m = pd.read_parquet(c); m["gi"] = m.phot_g_mean_mag - m.Ibl; m = m[(m.sep < .5) & (m.gi < 4.5) & (m.gi > -.8) & (m.phot_g_mean_mag < 19.3)].sort_values("sep").drop_duplicates("ev"); V = pd.read_parquet(R + "/data/allsky/cat/VariMicrolensing.parquet"); m["dpac"] = m.source_id.isin(V.source_id)
m["sthE"] = ogle_more.predict(m); T = pd.read_parquet(R + "/data/ogle/targets.parquet"); T = T[~T.ev.str.startswith("KMT")]; m = m[~m.source_id.isin(T.source_id)].sort_values("sthE").drop_duplicates("source_id"); T = pd.concat([T, m], ignore_index=True); T["sn7"] = 7 * T.tE / 365.25 / T.sthE; T.to_parquet(R + "/data/ogle/targets.parquet"); print("new", len(m), "dpac", m.dpac.sum(), "total", len(T), "sthE<.5:", (m.sthE < .5).sum())
pr = [int(x) for x in open(R + "/data/lensing/prio.txt")][:28]; T = T.sort_values("sn7", ascending=False); open(R + "/data/lensing/prio.txt", "w").write("\n".join(map(str, pr + [i for i in T[T.sthE < 1.5].source_id if i not in pr])) + "\n"); print("queue", (T.sthE < 1.5).sum())
m[["ev", "source_id"]].assign(kmt=m.ev, star="", rest="").to_parquet(R + "/data/kmt/match_only.parquet")
