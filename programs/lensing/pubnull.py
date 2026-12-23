"""pubnull.py name sol n   the published event fitted to n neighbour stars of the same brightness (true answer theta_E = 0): distribution of theta_E / error and of the gain. Also leave-one-visit-out for the event itself."""
import sys, os; import numpy as np, pandas as pd, pubfit as F, pubpie as P; from gdr4 import tap, epochs
name, sol, n = sys.argv[1], sys.argv[2], int(sys.argv[3]); o = pd.read_csv(P.D + "/papers.csv"); b = pd.read_csv(P.D + "/papers_id.csv"); o["source_id"] = b.source_id.values; s = next(o[(o.name == name) & (o.sol == sol)].itertuples()); g = float(pd.read_csv(P.D + "/best.csv").set_index("source_id").gm[s.source_id]); bl = max(s.g, 0.) if s.g == s.g else 0.
r = F.fit(F.data(s.source_id), s.ra, s.dec, s, g=bl); q = lambda x: "%.2f (%.2f to %.2f), 5%% %.2f" % (*np.quantile(x, [.5, .16, .84]), np.quantile(x, .05)); print(f"{name} sol {sol}: theta_E {r['best']:.2f} +- {r['ebest']:.2f} gain {r['dL']:.1f} sv {r['sv0']} -> {r['sv']}; M {q(r['M'])}, P(M>1.4) {(r['M']>1.4).mean():.3f}, P(M>2.3) {(r['M']>2.3).mean():.3f}", flush=True)
d = F.data(s.source_id); L = [F.fit([x[np.arange(len(d[0])) != k] for x in d], s.ra, s.dec, s, n=30, g=bl) for k in range(len(d[0]))]; print("leave one visit out: theta_E %.2f to %.2f, gain %.1f to %.1f" % (min(x["best"] for x in L), max(x["best"] for x in L), min(x["dL"] for x in L), max(x["dL"] for x in L)), flush=True)
c = tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS gm,DISTANCE(POINT({s.ra},{s.dec}),POINT(ra,dec)) AS sep FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({s.ra},{s.dec},0.08)) AND phot_g_mean_mag BETWEEN {g-.35} AND {g+.35} AND source_id<>{s.source_id}").sort_values("sep").head(n); ids = [int(i) for i in c.source_id]
for k in range(0, len(ids), 25):
    try: epochs.fetch(ids[k:k + 25], "EPOCH_ASTROMETRY", chunk=25)
    except Exception as e: print("fetch", repr(e)[:100], flush=True)
O = []
for i in ids:
    if not os.path.exists(f"{epochs.CACHE}/EPOCH_ASTROMETRY/{i}.parquet"): continue
    d = F.data(i)
    if len(d[0]) < 15: continue
    z = F.fit(d, s.ra, s.dec, s, n=2, g=bl); O.append((i, z["best"], z["ebest"], z["dL"], z["sv0"]))
x = pd.DataFrame(O, columns="source_id best e dL sv".split()); x.to_csv(P.D + f"/null_{name}{sol}.csv", index=False); t = x.best / x.e
if len(x): print(f"{len(x)} neighbour stars: theta_E scatter {1.4826*np.median(np.abs(x.best-x.best.median())):.2f}, median error {x.e.median():.2f}; ratio scatter {1.4826*np.median(np.abs(t-t.median())):.2f}, std {t.std():.2f}; theta_E/err above {r['best']/r['ebest']:.2f}: {(t >= r['best']/r['ebest']).sum()}, below minus that {(t <= -r['best']/r['ebest']).sum()}; gain above {r['dL']:.1f}: {(x.dL >= r['dL']).sum()}")
