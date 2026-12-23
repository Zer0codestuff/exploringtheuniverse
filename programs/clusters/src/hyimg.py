"""Round 5 goal 1 (a): DR4 residual images of accelerating members (G < 13) and of quiet members of like brightness. get | read"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/planets/src", "programs/clusters/src"]; import resimg as I, hybh as Y
t = Y.table(); m = t[(t.r < 12) & (t.dv < 3) & (t.g < 13)].copy(); s = m[m.acc.fillna(False).astype(bool)]; q = m[~m.acc.fillna(False).astype(bool) & m.solution_type.isna() & (m.pull < .05)]
rng = np.random.default_rng(1); c = set()
for g in s.g: # two quiet stars nearest in brightness per signal
    k = (q.g - g).abs().sort_values().index[:6]; c |= set(rng.choice(k, min(2, len(k)), replace=False))
q = q.loc[sorted(c)]
if __name__ == "__main__":
    print(Y.D, "signals", len(s), "quiet", len(q), flush=True)
    if sys.argv[1] == "get": I.get(list(s.source_id) + list(q.source_id)); sys.exit()
    R = []
    for n, d in (("signal", s), ("quiet", q)):
        for z in d.itertuples():
            try: o = I.prof(z.source_id)
            except FileNotFoundError: continue
            R.append(dict(source_id=z.source_id, kind=n, g=z.g, pull=z.pull, rbh=z.rbh, plx=z.plx, **{k: v for k, v in o.items() if k != "sid"}))
    R = pd.DataFrame(R); R["f"] = 10 ** (-.4 * (R.g - 11)); R.to_parquet(Y.D + "hyimg.parquet")
    for a, b in I.RB: R[f"c{a}"] = R[f"pk{a}"] / R.f
    print(R.groupby("kind")[[f"c{a}" for a, b in I.RB]].describe(percentiles=[.5, .9]).T.round(2).to_string())
