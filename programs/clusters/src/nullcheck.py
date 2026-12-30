"""Check asked by the coordinator on 12-29: is an injected star judged like a real one? (a) false alarms from flips of real pairs, (b) injections only into quiet stars, (c) control on real known pairs (NSS orbits of DR4) against the injections, cluster and field apart."""
import glob, numpy as np, pandas as pd; from scipy.stats import beta
rule = lambda d: ((d.T7 > 35) | ((d.To > 45) & ~(((d.P - 1).abs() < .04) | ((d.P - .5).abs() < .015)))) & (d.s2 < 2.5) & (d.A < 1.3)
import pyarrow.parquet as pq
X = pd.read_parquet("data/clusters/r8/orb_a.parquet", columns=["source_id", "solution_type", "period", "semi_major_axis", "significance"]); X = X[X.solution_type.isin(["Orbital", "AstroSpectroSB1"]) & (X.significance > 12) & X.semi_major_axis.notna()].drop_duplicates("source_id").set_index("source_id"); print("astrometric orbits of DR4 with significance above 12:", len(X))      # OrbitalPoorlyConstrained and Alternative left out
def study(nm, d, grp, D):
    d["ok"] = rule(d); a = d[d.kind == "data"].drop_duplicates("source_id").set_index("source_id"); i = d[d.kind == "inj"]; f = d[d.kind == "flip"]; print("==", nm)
    for g, S in grp.items():
        A = a[a.index.isin(S)]; F = f[f.source_id.isin(S)]; I = i[i.source_id.isin(S)].copy(); dt = F.source_id.map(A.ok).fillna(False).astype(bool); q = (A.T7 < 20) & (A.To < 30); print("  %-22s stars %6d pairs %5d | flips that pass: of pairs %d/%d, of other stars %d/%d -> false alarms per star %.5f as used, %.5f without the pairs | not quiet and no pair %.3f" % (g, len(A), A.ok.sum(), F.ok[dt].sum(), dt.sum(), F.ok[~dt].sum(), (~dt).sum(), F.ok.mean() if len(F) else 0, F.ok[~dt].mean() if len(F) else 0, (~q & ~A.ok).mean()))
        I["am"] = I.iM2 / (.8 + I.iM2)**(2 / 3) * I.iP**(2 / 3) / I.source_id.map(D); k = X[X.index.isin(A.index)].copy(); k["P0"] = k.period / 365.25; k = k[k.P0.between(.4, 5)]; k["ok"] = A.ok.reindex(k.index)
        for lo, hi in ((.05, .15), (.15, .4), (.4, 5)):
            z, w = k[k.semi_major_axis.between(lo, hi)], I[I.iP.between(.4, 5) & I.am.between(lo, hi)]
            if len(z) and len(w): w1 = w.assign(b=pd.cut(np.log(w.iP), 5)); e = np.mean([w.ok[(np.log(w.iP / p)).abs() < .35].mean() for p in z.P0]); n, m = len(z), z.ok.sum(); print("       known orbits of %.2f to %.2f mas: found %d of %d = %.2f (95%% %.2f to %.2f), injections of the same size and period %.2f (n %d)" % (lo, hi, m, n, m / n, beta.ppf(.025, m, n - m + 1) if m else 0, beta.ppf(.975, m + 1, n - m) if m < n else 1, e, len(w)))
import sys
if sys.argv[1] == "oc":
    s = pd.read_csv("nodes/open-clusters-keep-their-star-pairs/open_stars.csv.gz"); d = pd.read_parquet("data/clusters/oc/wide_oc.parquet"); print(len(d), d.kind.value_counts().to_dict()); D = (1 / (s.plx + .035).clip(lower=.02)); D.index = s.source_id; D = D[~D.index.duplicated()]
    study("open clusters", d, dict(cluster=set(s.source_id[s.role == 1]), field=set(s.source_id[s.role == 0])), D)
else:
    s = pd.read_csv("nodes/globular-clusters-lack-wide-binaries/stars.csv.gz"); print(s.matched.value_counts(dropna=False).to_dict(), s.cluster.eq("FIELD").sum()); fs = [f for f in glob.glob("data/clusters/wide*.parquet") if ".part" not in f]; print(fs); L = []
    for f in fs:
        n = pq.ParquetFile(f).schema.names
        if "kind" in n and "T7" in n: L.append(pd.read_parquet(f))
    d = pd.concat(L).drop_duplicates(["source_id", "kind", "iP", "T7"]); d = d[d.source_id.isin(s.source_id)]; print(len(d), d.kind.value_counts().to_dict()); D = s.set_index("source_id").D; D = D[~D.index.duplicated()]
    study("globular clusters", d, dict(cluster=set(s.source_id[s.cluster != "FIELD"]), field=set(s.source_id[s.cluster == "FIELD"])), D)
