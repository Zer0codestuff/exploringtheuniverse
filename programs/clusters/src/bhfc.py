"""Round 13, forecast: thresholds from shuffled visits, chance to find planted black holes, expected number at the share of NGC 3201 (1909.04050: 3 among 3,553 stars, one certain). No member's own result is read."""
import numpy as np, pandas as pd; R = "data/clusters/r13/"
def load(m): return pd.concat([pd.read_parquet(R + f"bh_{m}_{i}.parquet") for i in (0, 1, 2)])
S = pd.read_parquet(R + "bh_st.parquet").set_index("source_id"); GB, NB = [0, 12, 13, 13.5, 14.6], [7, 11, 16, 199]
def bins(d): d["g"] = d.source_id.map(S.grvs); d["gb"] = pd.cut(d.g, GB, labels=False); d["nb"] = pd.cut(d.nv.clip(lower=8), NB, labels=False); return d
def T0():
    """in each bin the smallest T0 >= the 99 percent point of all shuffled data for which (T > T0 and M > 3) leaves the bin's fair part of ONE false alarm in the whole sample"""
    d = bins(load("shuf")); n = d.source_id.nunique(); m = len(d) / n; t = {}
    for k, g in d.groupby(["gb", "nb"]): z = np.sort(g["T"][g.M > 3].values)[::-1]; a = m * len(g) / len(d); i = int(a); t[k] = max(g["T"].quantile(.99), z[min(i, len(z) - 1)] if len(z) else 0)
    return t, n, m
if __name__ == "__main__":
    t, n, m = T0(); print(n, "giants of clusters with 8 or more visits;", int(m), "shuffles each"); print("T0 (rows G_RVS <12, 12-13, 13-13.5, >13.5; columns visits 8-11, 12-16, >16):"); print(pd.Series(t).unstack().round(1).to_string()); ok = lambda d: (d["T"] > [t.get((a, b), 99) for a, b in zip(d.gb, d.nb)]) & (d.M > 3)
    d = bins(load("shuf")); print("false alarms in the sample from noise: %.2f" % (ok(d).sum() / m)); f = bins(load("fld")); q = ok(f); print("comparison giants (halo, vt > 200 km/s): %d, pass the rule %d; by G_RVS %s" % (len(f), q.sum(), f[q].gb.value_counts().sort_index().to_dict())); fs = bins(load("fldshuf")); print("the same shuffled:", int(ok(fs).sum()))
    I = bins(load("inj")); I = I.join(S[["Rs", "rrh", "cluster", "MG0"]], on="source_id"); I["ok"] = ok(I); I["okT"] = I["T"] > [t.get((a, b), 99) for a, b in zip(I.gb, I.nb)]; I["pb"] = pd.cut(I.iP, [1, 3, 10, 30, 100, 300, 1000]); I.to_parquet(R + "bh_injok.parquet")
    print("share of giants that fit into the orbit (all masses):", I.groupby("pb").fit.mean().round(3).to_dict()); print("found / planted among those that fit:"); print(I[I.fit].pivot_table(index="iM", columns="pb", values="ok", observed=True).round(2).to_string()); print("the same without the mass rule:"); print(I[I.fit].pivot_table(index="iM", columns="pb", values="okT", observed=True).round(2).to_string()); print("by brightness, 10 to 1,000 d:"); print(I[I.fit & (I.iP > 10)].pivot_table(index="iM", columns="gb", values="ok").round(2).to_string())
    N = n
    for tag, k in (("all", I.iP > 0), ("inside the half-light radius", I.rrh < 1)):
        J = I[k]; nn = J.source_id.nunique(); 
        for M in (5, 10): 
            a = [(J[(J.iM == M) & J.iP.between(*b)].ok & J[(J.iM == M) & J.iP.between(*b)].fit).mean() for b in ((1.5, 3.3), (110, 250), (500, 1000))]; e = nn / 3553 / .85 * np.array(a); print("%s, %d giants, %d solar masses: chance (fit and found) at 2.2, 167, 764 d: %s; expected number at the share of NGC 3201: %.2f for the certain one alone (167 d), %.2f for all three" % (tag, nn, M, np.round(a, 2), e[1], e.sum()))
