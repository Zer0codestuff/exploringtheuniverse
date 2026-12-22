"""Occurrence limit on black hole companions of cluster giants: scanned members x efficiency of the complete chain (scan, vet, frozen rule, neighbour mask, final cuts).
Injections are re-weighted so that each cluster counts as in the scanned sample. Zero candidates: 95 percent limit = 3.0 / sum of efficiencies."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import revet as R
st = pd.read_parquet("data/clusters/stars.parquet").set_index("source_id"); sc = pd.concat([pd.read_parquet(f"data/clusters/scan_g{i}.parquet", columns=["source_id"]) for i in (1, 2)]).drop_duplicates(); sc = sc[sc.source_id.isin(st.index[st.mem])]; cl = st.cluster.reindex(sc.source_id); Ncl = cl.value_counts(); print("members scanned", len(sc), "clusters", len(Ncl))
B = [(.055, .3), (.3, 1), (1, 10), (10, 30), (30, 100)]; out = []
for M, f in ((5, "inj_5"), (10, "inj_10b"), (30, "inj_30")):
    if not os.path.exists(f"data/clusters/{f}.parquet"): continue
    d = pd.read_parquet(f"data/clusters/{f}.parquet"); d = d.join(st[["cluster", "ipd_frac_multi_peak", "ipd_gof_harmonic_amplitude", "rrh"]], on="source_id"); d["drv"] = np.nan
    d["fz"] = R.frozen(d, "v_"); d["ok"] = d.fz & R.final(d); w = d.cluster.map(Ncl) / d.cluster.map(d.cluster.value_counts()); w *= len(sc) / w.sum()
    for lo, hi in B: m = d.iP.between(lo, hi); e = (w * d.ok)[m].sum() / w[m].sum(); q = d.ok[m].sum(); out.append((M, lo, hi, m.sum(), q, e, e * len(sc), 3.0 / (e * len(sc)) if e else np.nan)); 
    m = d.iP.between(.3, 10); e = (w * d.ok)[m].sum() / w[m].sum(); print(f"{M} Msun, P 0.3 to 10 yr: efficiency {e:.3f} ({d.ok[m].sum()} of {m.sum()}), effective stars {e*len(sc):.0f}, 95% limit on the fraction with such a companion {3/(e*len(sc)):.2e}")
    for a, b in ((0, .5), (.5, 1), (1, 6)): k = m & d.rrh.between(a, b); n = (st.rrh.reindex(sc.source_id).between(a, b)).sum(); print(f"    r/rh {a}-{b}: efficiency {(w*d.ok)[k].sum()/w[k].sum():.3f}, stars {n}")
print(pd.DataFrame(out, columns="M2 Pmin Pmax n rec eff Neff lim95".split()).to_string(float_format=lambda x: f"{x:.3g}"))
